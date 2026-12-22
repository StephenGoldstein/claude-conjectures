#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <zlib.h>

/*
 * Fast, strictly symmetric Young-Repeat, Inverted-Repeat/Hairpin, and
 * Clustered Transition Run Scanner (A->G / T->C vs G->A / C->T).
 *
 * Key properties:
 * 1. Single 3-letter {R={A,G}, C, T} 28-mer index on BOTH strands:
 *    - Exact 1:1 symmetry between ADAR channel (AG+, TC-) and Control channel (GA+, CT-)
 *    - Direct and inverted repeat copies cluster together automatically
 * 2. Strict tandem-satellite & low-complexity filter (periods 1..60, 4-mer entropy >= 4.0 bits,
 *    all 4 nucleotides >= 6%) applied identically to consensus before scanning copies
 * 3. Measures exact non-redundant young_repeat_bp, young_hairpin_5kb_bp, young_hairpin_3kb_bp
 * 4. Scores ADAR/APOBEC 5'/3' flanking motifs, hairpin-arm vs unpaired-flank rates,
 *    and multi-copy shared-edit subfamilies (Follow-up #1)
 */

#define KMER_LEN 28
#define MAX_EXT 600
#define WIN_LEN (2 * MAX_EXT + KMER_LEN)
#define MIN_COPIES 5
#define MAX_CONS_SAMPLE 64
#define MAX_BUCKET_SCAN 2048
#define MIN_ALN_LEN 120
#define IR_WINDOW_5KB 5000
#define IR_WINDOW_3KB 3000

static inline uint8_t enc_base(char c) {
    if (c=='A'||c=='a') return 0;
    if (c=='C'||c=='c') return 1;
    if (c=='G'||c=='g') return 2;
    if (c=='T'||c=='t') return 3;
    return 4;
}
static inline uint8_t comp_base(uint8_t b) {
    return (b < 4) ? (3 - b) : 4;
}

typedef struct {
    char *name;
    uint8_t *seq;
    uint8_t *dust;     /* 1 = low complexity / homopolymer */
    uint8_t *rep_mask; /* bit 0: young repeat, bit 1: hairpin <=5kb, bit 2: hairpin <=3kb, bit 3: scanned */
    uint32_t len;
} Contig;

typedef struct {
    uint64_t key;
    uint32_t cid;
    uint32_t pos;
    uint8_t strand; /* 0 = fwd, 1 = revcomp */
} KmerHit;

typedef struct {
    uint32_t cid;
    uint32_t start;
    uint32_t end;
    uint32_t aln_gstart;
    uint32_t aln_gend;
    uint8_t channel; /* 0=AG(+), 1=TC(-), 2=GA(+), 3=CT(-) */
    uint8_t strand;  /* 0=+, 1=- */
    int n_target;
    int n_other;
    int n_rev_dir;
    int n_opp_strand;
    int n_anc_same;
    int aln_len;
    int run_len;
    int fam_size;
    int n_sharing;
    int has_ir_3kb;
    int has_ir_5kb;
    int has_ir_10kb;
    int ir_dist;
    int ir_arm_len;
    int in_arm_mut;
    int in_arm_unmut;
    int flank_mut;
    int flank_unmut;
    int up5_mut[4];
    int up5_unmut[4];
    int dn3_mut[4];
    int dn3_unmut[4];
    uint16_t mut_offsets[256]; /* offsets relative to aln_gstart on genomic '+' */
    uint16_t unmut_offsets[512];
    int n_mut_off;
    int n_unmut_off;
} RunHit;

static Contig *contigs = NULL;
static uint32_t n_contigs = 0;
static uint32_t cap_contigs = 0;
static uint64_t total_bp = 0;

static void add_contig(const char *name, uint8_t *seq, uint32_t len) {
    if (len < 1000) { free(seq); return; }
    if (n_contigs == cap_contigs) {
        cap_contigs = cap_contigs ? cap_contigs * 2 : 256;
        contigs = realloc(contigs, cap_contigs * sizeof(Contig));
    }
    Contig *c = &contigs[n_contigs++];
    c->name = strdup(name);
    c->seq = seq;
    c->len = len;
    c->dust = calloc(len, 1);
    c->rep_mask = calloc(len, 1);
    total_bp += len;
}

static void load_fasta_gz(const char *path) {
    gzFile fp = gzopen(path, "rb");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    char buf[1 << 16];
    char cur_name[256] = "";
    uint8_t *cur_seq = NULL;
    uint32_t cur_len = 0, cur_cap = 0;
    while (gzgets(fp, buf, sizeof(buf))) {
        if (buf[0] == '>') {
            if (cur_seq) add_contig(cur_name, cur_seq, cur_len);
            char *p = buf + 1;
            int i = 0;
            while (*p && *p != ' ' && *p != '\t' && *p != '\n' && *p != '\r' && i < 250)
                cur_name[i++] = *p++;
            cur_name[i] = '\0';
            cur_cap = 65536;
            cur_seq = malloc(cur_cap);
            cur_len = 0;
        } else {
            for (char *p = buf; *p; p++) {
                if (*p <= ' ') continue;
                if (cur_len == cur_cap) {
                    cur_cap = cur_cap < (1u << 24) ? cur_cap * 2 : cur_cap + (1u << 23);
                    cur_seq = realloc(cur_seq, cur_cap);
                }
                cur_seq[cur_len++] = enc_base(*p);
            }
        }
    }
    if (cur_seq) add_contig(cur_name, cur_seq, cur_len);
    gzclose(fp);
}

static void mask_dust(Contig *c) {
    uint32_t len = c->len;
    uint8_t *s = c->seq;
    uint8_t *d = c->dust;
    uint32_t i = 0;
    while (i < len) {
        if (s[i] >= 4) { d[i] = 1; i++; continue; }
        uint32_t j = i + 1;
        while (j < len && s[j] == s[i]) j++;
        if (j - i >= 6) { for (uint32_t k = i; k < j; k++) d[k] = 1; }
        i = j;
    }
    for (i = 0; i + 12 <= len; ) {
        if (s[i] < 4 && s[i+1] < 4 && s[i] != s[i+1]) {
            uint32_t j = i + 2;
            while (j < len && s[j] == s[i + ((j - i) & 1)]) j++;
            if (j - i >= 12) {
                for (uint32_t k = i; k < j; k++) d[k] = 1;
                i = j;
                continue;
            }
        }
        i++;
    }
    for (i = 0; i + 64 <= len; i += 16) {
        int tri[64] = {0}, valid = 0, top1 = 0, top2 = 0;
        for (uint32_t k = i; k + 3 <= i + 64; k++) {
            if (s[k] < 4 && s[k+1] < 4 && s[k+2] < 4) {
                tri[(s[k] << 4) | (s[k+1] << 2) | s[k+2]]++;
                valid++;
            }
        }
        if (valid < 40) { for (uint32_t k = i; k < i + 64; k++) d[k] = 1; continue; }
        for (int t = 0; t < 64; t++) {
            if (tri[t] > top1) { top2 = top1; top1 = tri[t]; }
            else if (tri[t] > top2) top2 = tri[t];
        }
        if ((top1 + top2) * 100 >= valid * 55) {
            for (uint32_t k = i; k < i + 64; k++) d[k] = 1;
        }
    }
}

/* Strictly symmetric complexity & tandem-satellite filter on a sequence slice */
static int is_complex_sequence(const uint8_t *seq, int L, int R) {
    int n = 0;
    int bc[4] = {0};
    int k4[256] = {0};
    int nk4 = 0;
    for (int i = L; i <= R; i++) {
        if (seq[i] < 4) { bc[seq[i]]++; n++; }
        if (i + 3 <= R && seq[i] < 4 && seq[i+1] < 4 && seq[i+2] < 4 && seq[i+3] < 4) {
            k4[(seq[i]<<6)|(seq[i+1]<<4)|(seq[i+2]<<2)|seq[i+3]]++;
            nk4++;
        }
    }
    if (n < 60 || nk4 < 50) return 0;
    /* 1. Every nucleotide must be >= 6% (kills purine-only, AT-only, 2-letter/3-letter satellites) */
    for (int b = 0; b < 4; b++) {
        if (bc[b] * 100 < n * 6) return 0;
    }
    /* 2. 4-mer Shannon entropy >= 4.2 bits (complex TEs ~ 5.5-7.5 bits; satellites <= 3.8 bits) */
    double H = 0.0;
    for (int i = 0; i < 256; i++) {
        if (k4[i] > 0) {
            double p = (double)k4[i] / (double)nk4;
            H -= p * log2(p);
        }
    }
    if (H < 4.2) return 0;
    /* 3. Tandem periodicity test for periods p = 1..60 (exact or {R,C,T} match >= 65%) */
    int len = R - L + 1;
    for (int p = 1; p <= 60 && p * 2 < len; p++) {
        int m = 0, tot = 0;
        for (int i = L; i + p <= R; i++) {
            uint8_t a = seq[i], b = seq[i + p];
            if (a < 4 && b < 4) {
                tot++;
                if (a == b) m++;
            }
        }
        if (tot >= 40 && m * 100 >= tot * 65) return 0;
    }
    return 1;
}

static inline int cmp_kmer(const void *a, const void *b) {
    const KmerHit *x = (const KmerHit *)a;
    const KmerHit *y = (const KmerHit *)b;
    if (x->key < y->key) return -1;
    if (x->key > y->key) return 1;
    if (x->cid < y->cid) return -1;
    if (x->cid > y->cid) return 1;
    if (x->pos < y->pos) return -1;
    if (x->pos > y->pos) return 1;
    return (int)x->strand - (int)y->strand;
}

static inline uint8_t get_oriented_base(const Contig *c, uint32_t seed_pos, uint8_t strand, int offset, uint8_t *is_dust) {
    int64_t gpos = (strand == 0) ? ((int64_t)seed_pos + offset)
                                 : ((int64_t)seed_pos + (KMER_LEN - 1) - offset);
    if (gpos < 0 || gpos >= (int64_t)c->len) { *is_dust = 1; return 4; }
    *is_dust = c->dust[gpos];
    uint8_t b = c->seq[gpos];
    return (strand == 0) ? b : comp_base(b);
}

static void check_local_hairpin(const Contig *c, uint32_t rstart, uint32_t rend, uint8_t channel,
                                int *has_3kb, int *has_5kb, int *has_10kb,
                                int *best_dist, int *best_arm_len,
                                uint32_t *arm_gstart, uint32_t *arm_gend) {
    int is_pyr = (channel == 1 || channel == 3); /* TC or CT on + strand */
    *has_3kb = *has_5kb = *has_10kb = 0;
    *best_dist = -1;
    *best_arm_len = 0;
    *arm_gstart = rstart;
    *arm_gend = rstart;

    uint32_t rlen = rend - rstart;
    if (rlen < 35) return;
    int64_t wstart = (int64_t)rstart - 10000;
    if (wstart < 0) wstart = 0;
    int64_t wend = (int64_t)rend + 10000;
    if (wend > (int64_t)c->len) wend = c->len;

    int n_seeds = 0;
    uint32_t seed_keys[128], seed_offs[128];
    int step = rlen > 240 ? (int)(rlen / 60) : 4;
    if (step < 1) step = 1;
    for (uint32_t off = 0; off + 13 <= rlen && n_seeds < 128; off += step) {
        uint32_t key = 0;
        int ok = 1;
        for (int k = 0; k < 13; k++) {
            uint8_t b = c->seq[rstart + off + k];
            if (b >= 4) { ok = 0; break; }
            uint32_t code = is_pyr ? ((b == 1 || b == 3) ? 2 : (b == 0 ? 0 : 1)) : ((b == 0 || b == 2) ? 2 : (b == 1 ? 0 : 1));
            key = key * 3 + code;
        }
        if (ok) { seed_keys[n_seeds] = key; seed_offs[n_seeds] = off; n_seeds++; }
    }
    if (n_seeds == 0) return;

    int head[256], next_s[128];
    for (int i = 0; i < 256; i++) head[i] = -1;
    for (int i = 0; i < n_seeds; i++) {
        uint32_t h = (seed_keys[i] ^ (seed_keys[i] >> 8)) & 255;
        next_s[i] = head[h]; head[h] = i;
    }

    int best_score = 0;
    for (int64_t p = wstart; p + 13 <= wend; p++) {
        if (p + 13 > (int64_t)rstart && p < (int64_t)rend) continue;
        uint32_t key = 0;
        int ok = 1;
        for (int k = 12; k >= 0; k--) {
            uint8_t b = comp_base(c->seq[p + k]);
            if (b >= 4) { ok = 0; break; }
            uint32_t code = is_pyr ? ((b == 1 || b == 3) ? 2 : (b == 0 ? 0 : 1)) : ((b == 0 || b == 2) ? 2 : (b == 1 ? 0 : 1));
            key = key * 3 + code;
        }
        if (!ok) continue;
        uint32_t h = (key ^ (key >> 8)) & 255;
        for (int si = head[h]; si != -1; si = next_s[si]) {
            if (seed_keys[si] != key) continue;
            int64_t r_mid = (int64_t)rstart + seed_offs[si];
            int64_t q_mid = p + 12;
            int l_ext = 0, best_l = 0, best_l_sc = 0, sc = 0;
            while (r_mid - l_ext - 1 >= (int64_t)rstart - 200 && r_mid - l_ext - 1 >= 0 &&
                   q_mid + l_ext + 1 < (int64_t)c->len && l_ext < 800) {
                l_ext++;
                uint8_t b1 = c->seq[r_mid - l_ext];
                uint8_t b2 = comp_base(c->seq[q_mid + l_ext]);
                if (b1 >= 4 || b2 >= 4) break;
                int match = (b1 == b2) || (!is_pyr && ((b1 == 2 && b2 == 0) || (b1 == 0 && b2 == 2))) || (is_pyr && ((b1 == 1 && b2 == 3) || (b1 == 3 && b2 == 1)));
                sc += match ? 1 : -3;
                if (sc > best_l_sc) { best_l_sc = sc; best_l = l_ext; }
                if (sc < best_l_sc - 12) break;
            }
            int r_ext = 12, best_r = 12, best_r_sc = 0;
            sc = 0;
            while (r_mid + r_ext + 1 < (int64_t)rend + 200 && r_mid + r_ext + 1 < (int64_t)c->len &&
                   q_mid - r_ext - 1 >= 0 && r_ext < 800) {
                r_ext++;
                uint8_t b1 = c->seq[r_mid + r_ext];
                uint8_t b2 = comp_base(c->seq[q_mid - r_ext]);
                if (b1 >= 4 || b2 >= 4) break;
                int match = (b1 == b2) || (!is_pyr && ((b1 == 2 && b2 == 0) || (b1 == 0 && b2 == 2))) || (is_pyr && ((b1 == 1 && b2 == 3) || (b1 == 3 && b2 == 1)));
                sc += match ? 1 : -3;
                if (sc > best_r_sc) { best_r_sc = sc; best_r = r_ext; }
                if (sc < best_r_sc - 12) break;
            }
            int alen = best_l + best_r + 1;
            if (alen < 35) continue;
            int64_t a1_s = r_mid - best_l, a1_e = r_mid + best_r;
            int64_t a2_s = q_mid - best_r, a2_e = q_mid + best_l;
            if (a1_s <= a2_e && a2_s <= a1_e) continue;
            int matches = 0, exact_m = 0;
            for (int k = -best_l; k <= best_r; k++) {
                uint8_t b1 = c->seq[r_mid + k];
                uint8_t b2 = comp_base(c->seq[q_mid - k]);
                if (b1 == b2) { matches++; exact_m++; }
                else if ((!is_pyr && ((b1 == 2 && b2 == 0) || (b1 == 0 && b2 == 2))) || (is_pyr && ((b1 == 1 && b2 == 3) || (b1 == 3 && b2 == 1)))) matches++;
            }
            if (matches * 100 >= alen * 80 && exact_m * 100 >= alen * 65) {
                int dist = (a2_s > a1_e) ? (int)(a2_s - a1_e) : (int)(a1_s - a2_e);
                if (dist <= 10000) {
                    *has_10kb = 1;
                    if (dist <= 5000) *has_5kb = 1;
                    if (dist <= 3000) *has_3kb = 1;
                    if (alen > best_score) {
                        best_score = alen;
                        *best_arm_len = alen;
                        *best_dist = dist;
                        *arm_gstart = (uint32_t)a1_s;
                        *arm_gend = (uint32_t)(a1_e + 1);
                    }
                }
            }
        }
    }
}

static int cmp_run(const void *a, const void *b) {
    const RunHit *x = (const RunHit *)a;
    const RunHit *y = (const RunHit *)b;
    if (x->cid != y->cid) return (x->cid < y->cid) ? -1 : 1;
    if (x->channel != y->channel) return (int)x->channel - (int)y->channel;
    if (x->start != y->start) return (x->start < y->start) ? -1 : 1;
    return (x->n_target > y->n_target) ? -1 : 1;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <genome.fna.gz> <runs_out.tsv> [stride]\n", argv[0]);
        return 1;
    }
    const char *fna_path = argv[1];
    const char *runs_path = argv[2];
    int stride = (argc >= 4) ? atoi(argv[3]) : 0;

    load_fasta_gz(fna_path);
    if (stride <= 0) {
        if (total_bp > 1200000000ULL) stride = 32;
        else if (total_bp > 500000000ULL) stride = 20;
        else stride = 14;
    }

    for (uint32_t ci = 0; ci < n_contigs; ci++) mask_dust(&contigs[ci]);

    size_t est_kmers = (size_t)((total_bp / stride + 1024) * 2);
    KmerHit *hits = malloc(est_kmers * sizeof(KmerHit));
    if (!hits) { fprintf(stderr, "OOM allocating %zu kmers\n", est_kmers); return 1; }
    size_t n_hits = 0;

    for (uint32_t ci = 0; ci < n_contigs; ci++) {
        Contig *c = &contigs[ci];
        if (c->len < KMER_LEN + 100) continue;
        for (uint32_t p = 0; p + KMER_LEN <= c->len; p += (uint32_t)stride) {
            uint64_t kf = 0, kr = 0;
            int dust_cnt = 0, has_n = 0, cnt_c = 0, cnt_t = 0, cnt_r = 0;
            for (int k = 0; k < KMER_LEN; k++) {
                uint8_t b = c->seq[p + k];
                if (b >= 4) { has_n = 1; break; }
                if (c->dust[p + k]) dust_cnt++;
                uint64_t cf = (b == 0 || b == 2) ? 2 : (b == 1 ? 0 : 1);
                kf = kf * 3 + cf;
                if (cf == 0) cnt_c++; else if (cf == 1) cnt_t++; else cnt_r++;
            }
            if (has_n || dust_cnt > 4) continue;
            if (cnt_r <= 20 && cnt_c >= 3 && cnt_t >= 3) {
                if (n_hits == est_kmers) {
                    est_kmers = est_kmers * 3 / 2 + 1024;
                    hits = realloc(hits, est_kmers * sizeof(KmerHit));
                }
                hits[n_hits++] = (KmerHit){kf, ci, p, 0};
            }
            int r_c = 0, r_t = 0, r_r = 0;
            for (int k = KMER_LEN - 1; k >= 0; k--) {
                uint8_t b = comp_base(c->seq[p + k]);
                uint64_t cr = (b == 0 || b == 2) ? 2 : (b == 1 ? 0 : 1);
                kr = kr * 3 + cr;
                if (cr == 0) r_c++; else if (cr == 1) r_t++; else r_r++;
            }
            if (r_r <= 20 && r_c >= 3 && r_t >= 3) {
                if (n_hits == est_kmers) {
                    est_kmers = est_kmers * 3 / 2 + 1024;
                    hits = realloc(hits, est_kmers * sizeof(KmerHit));
                }
                hits[n_hits++] = (KmerHit){kr, ci, p, 1};
            }
        }
    }

    qsort(hits, n_hits, sizeof(KmerHit), cmp_kmer);

    RunHit *runs = NULL;
    size_t n_runs = 0, cap_runs = 0;
    uint64_t n_valid_clusters = 0, n_sat_rejected = 0;
    uint64_t n_ir_pairs_5kb = 0, n_ir_pairs_3kb = 0;
    double sum_nonag_div = 0.0;
    uint64_t cnt_nonag_div = 0;

    uint8_t cons_base[WIN_LEN], cons_conf[WIN_LEN];
    uint8_t sample_seqs[MAX_CONS_SAMPLE][WIN_LEN];

    size_t bi = 0;
    while (bi < n_hits) {
        size_t bj = bi + 1;
        while (bj < n_hits && hits[bj].key == hits[bi].key) bj++;
        size_t bsz = bj - bi;
        if (bsz < MIN_COPIES) { bi = bj; continue; }

        size_t uniq_idx[MAX_BUCKET_SCAN];
        size_t n_uniq = 0;
        size_t step_b = (bsz > MAX_BUCKET_SCAN) ? (bsz / MAX_BUCKET_SCAN) : 1;
        for (size_t k = bi; k < bj && n_uniq < MAX_BUCKET_SCAN; k += step_b) {
            if (n_uniq > 0) {
                KmerHit *prev = &hits[uniq_idx[n_uniq - 1]];
                KmerHit *cur = &hits[k];
                if (prev->cid == cur->cid && prev->strand == cur->strand &&
                    cur->pos < prev->pos + 80) continue;
            }
            uniq_idx[n_uniq++] = k;
        }
        if (n_uniq < MIN_COPIES) { bi = bj; continue; }

        /* Quick redundant-seed check: if >=85% of a small probe sample are already scanned, skip redundant overlapping seed */
        int probe_n = (n_uniq > 16) ? 16 : (int)n_uniq;
        int already = 0;
        for (int s = 0; s < probe_n; s++) {
            KmerHit *h = &hits[uniq_idx[(size_t)s * n_uniq / probe_n]];
            if (contigs[h->cid].rep_mask[h->pos] & 8) already++;
        }
        if (already * 100 >= probe_n * 85) { bi = bj; continue; }

        int n_samp = (n_uniq > MAX_CONS_SAMPLE) ? MAX_CONS_SAMPLE : (int)n_uniq;
        int col_cnt[WIN_LEN][5];
        memset(col_cnt, 0, sizeof(col_cnt));
        for (int s = 0; s < n_samp; s++) {
            KmerHit *h = &hits[uniq_idx[(size_t)s * n_uniq / n_samp]];
            Contig *c = &contigs[h->cid];
            for (int w = 0; w < WIN_LEN; w++) {
                uint8_t d = 0;
                uint8_t b = get_oriented_base(c, h->pos, h->strand, w - MAX_EXT, &d);
                sample_seqs[s][w] = b;
                col_cnt[w][b]++;
            }
        }

        for (int w = 0; w < WIN_LEN; w++) {
            int tot = n_samp - col_cnt[w][4];
            if (tot < MIN_COPIES) { cons_base[w] = 4; cons_conf[w] = 0; continue; }
            int best_b = 0, best_c = col_cnt[w][0];
            for (int b = 1; b < 4; b++) {
                if (col_cnt[w][b] > best_c) { best_c = col_cnt[w][b]; best_b = b; }
            }
            int r_tot = col_cnt[w][0] + col_cnt[w][2];
            int best_rct = r_tot;
            if (col_cnt[w][1] > best_rct) best_rct = col_cnt[w][1];
            if (col_cnt[w][3] > best_rct) best_rct = col_cnt[w][3];
            if (best_rct * 100 >= tot * 65) {
                cons_base[w] = (uint8_t)best_b;
                cons_conf[w] = (best_c * 100 >= tot * 80) ? 1 : 0;
            } else {
                cons_base[w] = 4;
                cons_conf[w] = 0;
            }
        }

        int cons_L = MAX_EXT, bad_streak = 0;
        while (cons_L > 0) {
            if (cons_base[cons_L - 1] < 4) { cons_L--; bad_streak = 0; }
            else if (++bad_streak <= 3) cons_L--;
            else { cons_L += bad_streak - 1; break; }
        }
        int cons_R = MAX_EXT + KMER_LEN - 1;
        bad_streak = 0;
        while (cons_R + 1 < WIN_LEN) {
            if (cons_base[cons_R + 1] < 4) { cons_R++; bad_streak = 0; }
            else if (++bad_streak <= 3) cons_R++;
            else { cons_R -= bad_streak - 1; break; }
        }
        if (cons_R - cons_L + 1 < MIN_ALN_LEN) { bi = bj; continue; }

        /* Reject tandem/minisatellite/low-complexity repeat families BEFORE scanning all copies! */
        if (!is_complex_sequence(cons_base, cons_L, cons_R)) {
            n_sat_rejected++;
            bi = bj;
            continue;
        }
        n_valid_clusters++;

        uint8_t *has_ir5 = calloc(n_uniq, 1);
        uint8_t *has_ir3 = calloc(n_uniq, 1);
        for (size_t u = 0; u < n_uniq; u++) {
            KmerHit *hu = &hits[uniq_idx[u]];
            for (size_t v = u + 1; v < n_uniq; v++) {
                KmerHit *hv = &hits[uniq_idx[v]];
                if (hv->cid != hu->cid) break;
                uint32_t dist = hv->pos - hu->pos;
                if (dist > IR_WINDOW_5KB) break;
                if (hv->strand != hu->strand && dist >= 35) {
                    has_ir5[u] = has_ir5[v] = 1;
                    n_ir_pairs_5kb++;
                    if (dist <= IR_WINDOW_3KB) { has_ir3[u] = has_ir3[v] = 1; n_ir_pairs_3kb++; }
                }
            }
        }

        for (size_t u = 0; u < n_uniq; u++) {
            KmerHit *h = &hits[uniq_idx[u]];
            Contig *c = &contigs[h->cid];

            uint8_t cseq[WIN_LEN], cdust[WIN_LEN];
            int aL = MAX_EXT, aR = MAX_EXT + KMER_LEN - 1;
            for (int w = MAX_EXT; w <= aR; w++)
                cseq[w] = get_oriented_base(c, h->pos, h->strand, w - MAX_EXT, &cdust[w]);

            int mm_win = 0;
            for (int w = MAX_EXT - 1; w >= cons_L; w--) {
                uint8_t b = get_oriented_base(c, h->pos, h->strand, w - MAX_EXT, &cdust[w]);
                cseq[w] = b;
                uint8_t cb = cons_base[w];
                if (b >= 4) break;
                if (cb < 4) {
                    int is_nonag_mm = (b != cb) && !((cb == 0 && b == 2) || (cb == 2 && b == 0));
                    if (is_nonag_mm) mm_win += 4; else if (mm_win > 0) mm_win--;
                    if (mm_win >= 12) break;
                }
                aL = w;
            }
            mm_win = 0;
            for (int w = MAX_EXT + KMER_LEN; w <= cons_R; w++) {
                uint8_t b = get_oriented_base(c, h->pos, h->strand, w - MAX_EXT, &cdust[w]);
                cseq[w] = b;
                uint8_t cb = cons_base[w];
                if (b >= 4) break;
                if (cb < 4) {
                    int is_nonag_mm = (b != cb) && !((cb == 0 && b == 2) || (cb == 2 && b == 0));
                    if (is_nonag_mm) mm_win += 4; else if (mm_win > 0) mm_win--;
                    if (mm_win >= 12) break;
                }
                aR = w;
            }
            int alen = aR - aL + 1;
            if (alen < MIN_ALN_LEN) continue;

            int n_comp = 0, n_nonag = 0;
            for (int w = aL; w <= aR; w++) {
                uint8_t cb = cons_base[w], b = cseq[w];
                if (cb < 4 && b < 4) {
                    n_comp++;
                    if (b != cb && !((cb == 0 && b == 2) || (cb == 2 && b == 0))) n_nonag++;
                }
            }
            if (n_comp < MIN_ALN_LEN || n_nonag * 100 > n_comp * 4) continue;

            int64_t g1 = (h->strand == 0) ? ((int64_t)h->pos + (aL - MAX_EXT)) : ((int64_t)h->pos + (KMER_LEN - 1) - (aR - MAX_EXT));
            int64_t g2 = (h->strand == 0) ? ((int64_t)h->pos + (aR - MAX_EXT)) : ((int64_t)h->pos + (KMER_LEN - 1) - (aL - MAX_EXT));
            if (g1 < 0) g1 = 0;
            if (g2 >= (int64_t)c->len) g2 = (int64_t)c->len - 1;
            uint8_t mask_bits = 1 | (has_ir5[u] ? 2 : 0) | (has_ir3[u] ? 4 : 0);
            for (int64_t gp = g1; gp <= g2; gp++) c->rep_mask[gp] |= mask_bits;
            /* Mark interior region (trimming 100bp ends) as scanned */
            for (int64_t gp = g1 + 100; gp + 100 <= g2; gp++) c->rep_mask[gp] |= 8;

            if (u < 64) { sum_nonag_div += (double)n_nonag / (double)n_comp; cnt_nonag_div++; }

            for (int dir = 0; dir < 2; dir++) {
                uint8_t from_b = (dir == 0) ? 0 : 2;
                uint8_t to_b   = (dir == 0) ? 2 : 0;
                int cur_sc = 0, best_sc = 0, cur_s = aL, best_s = aL, best_e = aL - 1;
                for (int w = aL; w <= aR; w++) {
                    uint8_t cb = cons_base[w], b = cseq[w];
                    int val = 0;
                    if (cb < 4 && b < 4 && cons_conf[w]) {
                        if (cb == from_b && b == to_b) val = cdust[w] ? 0 : 1;
                        else if (b != cb) val = -4;
                    }
                    if (cur_sc + val < 0) { cur_sc = 0; cur_s = w + 1; }
                    else {
                        cur_sc += val;
                        if (cur_sc > best_sc) { best_sc = cur_sc; best_s = cur_s; best_e = w; }
                    }
                }
                if (best_sc < 8) continue;

                while (best_s <= best_e && !(cons_conf[best_s] && !cdust[best_s] && cons_base[best_s] == from_b && cseq[best_s] == to_b)) best_s++;
                while (best_e >= best_s && !(cons_conf[best_e] && !cdust[best_e] && cons_base[best_e] == from_b && cseq[best_e] == to_b)) best_e--;
                if (best_e < best_s) continue;

                /* Also verify the run sub-window itself is complex (not a satellite insert inside a TE!) */
                int subL = best_s > aL + 20 ? best_s - 20 : aL;
                int subR = best_e + 20 < aR ? best_e + 20 : aR;
                if (!is_complex_sequence(cons_base, subL, subR)) continue;

                int n_tgt = 0, n_oth = 0, n_rev = 0, n_opp = 0, n_anc = 0, n_dust_tgt = 0;
                int up5_m[4]={0}, up5_u[4]={0}, dn3_m[4]={0}, dn3_u[4]={0};
                int mut_cols[512], n_mut_cols = 0;
                for (int w = best_s; w <= best_e; w++) {
                    uint8_t cb = cons_base[w], b = cseq[w];
                    if (cb >= 4 || b >= 4 || !cons_conf[w]) continue;
                    if (cb == from_b) {
                        if (b == to_b) {
                            if (cdust[w]) n_dust_tgt++;
                            else {
                                n_tgt++;
                                if (n_mut_cols < 512) mut_cols[n_mut_cols++] = w;
                                if (w > aL && cons_base[w-1] < 4) up5_m[cons_base[w-1]]++;
                                if (w < aR && cons_base[w+1] < 4) dn3_m[cons_base[w+1]]++;
                            }
                        } else if (b == from_b) {
                            if (!cdust[w]) {
                                n_anc++;
                                if (w > aL && cons_base[w-1] < 4) up5_u[cons_base[w-1]]++;
                                if (w < aR && cons_base[w+1] < 4) dn3_u[cons_base[w+1]]++;
                            }
                        } else n_oth++;
                    } else if (b != cb) {
                        n_oth++;
                        if (cb == to_b && b == from_b) n_rev++;
                        if ((dir == 0 && cb == 3 && b == 1) || (dir == 1 && cb == 1 && b == 3)) n_opp++;
                    }
                }
                int rlen = best_e - best_s + 1;
                if (n_tgt < 8 || rlen < 30) continue;
                if (n_tgt * 100 < (n_tgt + n_oth) * 80) continue;
                if (n_oth * 1000 > rlen * 25 && n_oth > 2) continue;
                if (n_dust_tgt * 5 > n_tgt) continue;

                int64_t rg1 = (h->strand == 0) ? ((int64_t)h->pos + (best_s - MAX_EXT)) : ((int64_t)h->pos + (KMER_LEN - 1) - (best_e - MAX_EXT));
                int64_t rg2 = (h->strand == 0) ? ((int64_t)h->pos + (best_e - MAX_EXT) + 1) : ((int64_t)h->pos + (KMER_LEN - 1) - (best_s - MAX_EXT) + 1);
                if (rg1 < 0) rg1 = 0;
                if (rg2 > (int64_t)c->len) rg2 = c->len;

                int n_share = 0;
                for (int s = 0; s < n_samp; s++) {
                    int shared = 0;
                    for (int m = 0; m < n_mut_cols; m++)
                        if (sample_seqs[s][mut_cols[m]] == to_b) shared++;
                    if (shared * 2 >= n_mut_cols) n_share++;
                }
                if (n_share < 1) n_share = 1;

                RunHit rh;
                memset(&rh, 0, sizeof(rh));
                rh.cid = h->cid;
                rh.start = (uint32_t)rg1;
                rh.end = (uint32_t)rg2;
                rh.aln_gstart = (uint32_t)g1;
                rh.aln_gend = (uint32_t)(g2 + 1);
                rh.channel = (uint8_t)((dir == 0) ? (h->strand == 0 ? 0 : 1) : (h->strand == 0 ? 2 : 3));
                rh.strand = h->strand;
                rh.n_target = n_tgt;
                rh.n_other = n_oth;
                rh.n_rev_dir = n_rev;
                rh.n_opp_strand = n_opp;
                rh.n_anc_same = n_anc;
                rh.aln_len = alen;
                rh.run_len = rlen;
                rh.fam_size = (int)bsz;
                rh.n_sharing = n_share;
                rh.has_ir_5kb = has_ir5[u];
                rh.has_ir_3kb = has_ir3[u];
                for (int q = 0; q < 4; q++) {
                    rh.up5_mut[q] = up5_m[q]; rh.up5_unmut[q] = up5_u[q];
                    rh.dn3_mut[q] = dn3_m[q]; rh.dn3_unmut[q] = dn3_u[q];
                }
                /* Record mutated and unmutated genomic offsets across ENTIRE alignment [aL, aR] for arm-vs-flank check */
                for (int w = aL; w <= aR; w++) {
                    uint8_t cb = cons_base[w], b = cseq[w];
                    if (cb != from_b || !cons_conf[w] || cdust[w]) continue;
                    int64_t gp = (h->strand == 0) ? ((int64_t)h->pos + (w - MAX_EXT))
                                                  : ((int64_t)h->pos + (KMER_LEN - 1) - (w - MAX_EXT));
                    if (gp < (int64_t)rh.aln_gstart || gp >= (int64_t)rh.aln_gend) continue;
                    uint16_t off = (uint16_t)(gp - rh.aln_gstart);
                    if (b == to_b) {
                        if (rh.n_mut_off < 256) rh.mut_offsets[rh.n_mut_off++] = off;
                    } else if (b == from_b) {
                        if (rh.n_unmut_off < 512) rh.unmut_offsets[rh.n_unmut_off++] = off;
                    }
                }
                if (n_runs == cap_runs) {
                    cap_runs = cap_runs ? cap_runs * 2 : 1024;
                    runs = realloc(runs, cap_runs * sizeof(RunHit));
                }
                runs[n_runs++] = rh;
            }
        }
        free(has_ir5);
        free(has_ir3);
        bi = bj;
    }

    qsort(runs, n_runs, sizeof(RunHit), cmp_run);
    RunHit *dedup = malloc((n_runs + 1) * sizeof(RunHit));
    size_t n_dedup = 0;
    for (size_t i = 0; i < n_runs; i++) {
        if (n_dedup > 0) {
            RunHit *prev = &dedup[n_dedup - 1];
            if (prev->cid == runs[i].cid && prev->channel == runs[i].channel &&
                runs[i].start <= prev->end + 100) {
                if (runs[i].n_target > prev->n_target) *prev = runs[i];
                continue;
            }
        }
        dedup[n_dedup++] = runs[i];
    }

    FILE *out = fopen(runs_path, "w");
    fprintf(out, "contig\tstart\tend\tchannel\tstrand\tn_target\tn_other\tn_rev_dir\tn_opp_strand\tn_anc_same\trun_len\taln_len\tfam_size\tn_sharing\thas_ir_3kb\thas_ir_5kb\thas_ir_10kb\tir_dist\tir_arm_len\tin_arm_mut\tin_arm_unmut\tflank_mut\tflank_unmut\tup5_mut\tup5_unmut\tdn3_mut\tdn3_unmut\n");
    for (size_t i = 0; i < n_dedup; i++) {
        RunHit *r = &dedup[i];
        int h3=0, h5=0, h10=0, dist=-1, arm_len=0;
        uint32_t as=0, ae=0;
        check_local_hairpin(&contigs[r->cid], r->start, r->end, r->channel, &h3, &h5, &h10, &dist, &arm_len, &as, &ae);
        r->has_ir_3kb = r->has_ir_3kb || h3;
        r->has_ir_5kb = r->has_ir_5kb || h5;
        r->has_ir_10kb = h10;
        r->ir_dist = dist;
        r->ir_arm_len = arm_len;
        if (h10 && ae > as) {
            for (int k = 0; k < r->n_mut_off; k++) {
                uint32_t gp = r->aln_gstart + r->mut_offsets[k];
                if (gp >= as && gp < ae) r->in_arm_mut++; else r->flank_mut++;
            }
            for (int k = 0; k < r->n_unmut_off; k++) {
                uint32_t gp = r->aln_gstart + r->unmut_offsets[k];
                if (gp >= as && gp < ae) r->in_arm_unmut++; else r->flank_unmut++;
            }
        }
        const char *ch_str[4] = {"AG", "TC", "GA", "CT"};
        fprintf(out, "%s\t%u\t%u\t%s\t%c\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d,%d,%d,%d\t%d,%d,%d,%d\t%d,%d,%d,%d\t%d,%d,%d,%d\n",
            contigs[r->cid].name, r->start, r->end, ch_str[r->channel], r->strand ? '-' : '+',
            r->n_target, r->n_other, r->n_rev_dir, r->n_opp_strand, r->n_anc_same,
            r->run_len, r->aln_len, r->fam_size, r->n_sharing,
            r->has_ir_3kb, r->has_ir_5kb, r->has_ir_10kb, r->ir_dist, r->ir_arm_len,
            r->in_arm_mut, r->in_arm_unmut, r->flank_mut, r->flank_unmut,
            r->up5_mut[0], r->up5_mut[1], r->up5_mut[2], r->up5_mut[3],
            r->up5_unmut[0], r->up5_unmut[1], r->up5_unmut[2], r->up5_unmut[3],
            r->dn3_mut[0], r->dn3_mut[1], r->dn3_mut[2], r->dn3_mut[3],
            r->dn3_unmut[0], r->dn3_unmut[1], r->dn3_unmut[2], r->dn3_unmut[3]);
    }
    fclose(out);

    uint64_t yr_bp = 0, hp5_bp = 0, hp3_bp = 0;
    for (uint32_t ci = 0; ci < n_contigs; ci++) {
        uint8_t *m = contigs[ci].rep_mask;
        for (uint32_t p = 0; p < contigs[ci].len; p++) {
            if (m[p] & 1) yr_bp++;
            if (m[p] & 2) hp5_bp++;
            if (m[p] & 4) hp3_bp++;
        }
    }
    double mean_nonag_div = cnt_nonag_div ? (sum_nonag_div / cnt_nonag_div) : 0.0;
    printf("SUMMARY\ttotal_bp=%llu\tn_contigs=%u\tstride=%d\tyoung_repeat_bp=%llu\tyoung_hairpin_5kb_bp=%llu\tyoung_hairpin_3kb_bp=%llu\tn_valid_clusters=%llu\tn_sat_rejected=%llu\tn_ir_pairs_5kb=%llu\tn_ir_pairs_3kb=%llu\tmean_nonag_div=%.5f\tn_dedup_runs=%zu\n",
        (unsigned long long)total_bp, n_contigs, stride,
        (unsigned long long)yr_bp, (unsigned long long)hp5_bp, (unsigned long long)hp3_bp,
        (unsigned long long)n_valid_clusters, (unsigned long long)n_sat_rejected,
        (unsigned long long)n_ir_pairs_5kb, (unsigned long long)n_ir_pairs_3kb,
        mean_nonag_div, n_dedup);
    return 0;
}
