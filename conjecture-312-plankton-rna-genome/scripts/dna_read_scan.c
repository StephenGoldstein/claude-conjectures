/*
 * dna_read_scan.c — Fast, multi-mode DNA-to-RNA matcher for Conjecture #312 audit.
 *
 * Scans DNA FASTA or FASTQ streams (Logan c/ contigs, Logan u/ unitigs, or raw reads
 * piped from zstdcat / gzip -dc) against target RNA sequences in ONE pass using:
 *   Mode 1 (exact31): Canonical exact 31-mer hash table (strand-agnostic) + covered bp
 *                     + Logan ka:f: abundance accumulation + contiguous >=50bp / >=94%id check
 *   Mode 2 (exon25):  Canonical exact 25-mer seed -> ungapped extension >=30 bp with <=1 mm
 *                     (intron-aware short-exon detector)
 *   Mode 3 (ry41):    Canonical 41-mer in RY (purine/pyrimidine: A/G->0, C/T->1) alphabet
 *                     (transition-invariant -> detects heavily RNA-edited dinoflagellate templates!)
 *                     Verified: >=45 bp with <=1 transversion AND >=80% exact nt identity,
 *                     passing low-complexity filter.
 *
 * Usage:
 *   dna_read_scan <targets.fna> <summary_out.tsv> <forensic_hits_out.tsv> [forensic_prefix]
 *   Reads DNA FASTA or FASTQ from stdin.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <ctype.h>
#include <math.h>

#define K_EXACT 31
#define K_EXON  25
#define K_RY    41

#define MAX_TARGETS 100000
#define MAX_LINE 1048576

static uint8_t nt2bit[256];
static uint8_t nt2rc[256];
static uint8_t nt2ry[256];

static void init_tables(void) {
    memset(nt2bit, 4, 256);
    nt2bit['A'] = nt2bit['a'] = 0;
    nt2bit['C'] = nt2bit['c'] = 1;
    nt2bit['G'] = nt2bit['g'] = 2;
    nt2bit['T'] = nt2bit['t'] = 3;

    memset(nt2rc, 'N', 256);
    nt2rc['A'] = nt2rc['a'] = 'T';
    nt2rc['C'] = nt2rc['c'] = 'G';
    nt2rc['G'] = nt2rc['g'] = 'C';
    nt2rc['T'] = nt2rc['t'] = 'A';

    /* R (A/G) = 0, Y (C/T) = 1; complement of R is Y, complement of Y is R */
    memset(nt2ry, 2, 256);
    nt2ry['A'] = nt2ry['a'] = 0;
    nt2ry['G'] = nt2ry['g'] = 0;
    nt2ry['C'] = nt2ry['c'] = 1;
    nt2ry['T'] = nt2ry['t'] = 1;
}

typedef struct {
    char *name;
    char *seq;
    int len;
    int is_forensic;
    uint8_t *cov31;       /* per-bp coverage bitmap for exact31 */
    uint8_t *cov_ry;      /* per-bp coverage bitmap for ry41 */
    uint64_t n_exact31;   /* # DNA seqs with >=1 exact 31-mer */
    uint64_t n_strict50;  /* # DNA seqs with >=50 bp >=94% id (or full seq >=94% if seq<50) */
    uint64_t n_exon30;    /* # DNA seqs with >=30 bp <=1 mm (intron-aware exon seed) */
    uint64_t n_ry45;      /* # DNA seqs with >=45 bp <=1 tv & >=80% exact id (RNA-editing-aware) */
    double sum_ka31;      /* sum of Logan ka:f: of matching DNA seqs (exact31) */
    double max_ka31;      /* max Logan ka:f: */
    double sum_ka_exon30; /* sum of Logan ka:f: (exon30) */
    double sum_ka_ry45;   /* sum of Logan ka:f: (ry45) */
    double wsum_ka31;     /* matched-bp-weighted ka sum */
    uint64_t total_match_bp31;
} Target;

static Target *targets = NULL;
static int n_targets = 0;

/* Open-addressed hash table storing (key -> first_occ_idx, count) */
typedef struct {
    uint64_t key;
    uint32_t occ_start;
    uint32_t occ_count;
} HTEntry;

typedef struct {
    uint32_t tid;
    int32_t pos; /* >=0 means forward k-mer on target, <0 means -(pos+1) reverse strand */
} Occ;

typedef struct {
    HTEntry *tab;
    uint64_t mask;
    uint64_t size;
    Occ *occs;
    uint64_t n_occs;
} KmerIndex;

static inline uint64_t mix64(uint64_t h) {
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33;
    h *= 0xc4ceb9fe1a85ec53ULL;
    h ^= h >> 33;
    return h;
}

typedef struct {
    uint64_t key;
    uint32_t tid;
    int32_t pos;
} RawKmer;

static int cmp_rawkmer(const void *a, const void *b) {
    uint64_t ka = ((const RawKmer *)a)->key;
    uint64_t kb = ((const RawKmer *)b)->key;
    if (ka < kb) return -1;
    if (ka > kb) return 1;
    return 0;
}

static int is_low_complexity_nt(const char *s, int len) {
    int c[4] = {0, 0, 0, 0};
    int valid = 0;
    for (int i = 0; i < len; i++) {
        uint8_t b = nt2bit[(uint8_t)s[i]];
        if (b < 4) { c[b]++; valid++; }
    }
    if (valid < len) return 1;
    /* Reject if any single base > 65% or 2 bases > 90% */
    int max1 = 0, max2 = 0;
    for (int i = 0; i < 4; i++) {
        if (c[i] > max1) { max2 = max1; max1 = c[i]; }
        else if (c[i] > max2) { max2 = c[i]; }
    }
    if (max1 * 100 > len * 65) return 1;
    if ((max1 + max2) * 100 > len * 92) return 1;
    /* Reject simple dinucleotide/trinucleotide runs: count distinct 3-mers */
    uint8_t seen[64];
    memset(seen, 0, 64);
    int n3 = 0;
    for (int i = 0; i + 2 < len; i++) {
        int idx = (nt2bit[(uint8_t)s[i]] << 4) | (nt2bit[(uint8_t)s[i+1]] << 2) | nt2bit[(uint8_t)s[i+2]];
        if (!seen[idx]) { seen[idx] = 1; n3++; }
    }
    if (n3 < 10) return 1;
    return 0;
}

static int is_low_complexity_ry(uint64_t kmer, int k) {
    /* Require balanced R/Y (30%-70%) and >= 10 R<->Y transitions */
    int ones = __builtin_popcountll(kmer);
    if (ones < (k * 3) / 10 || ones > (k * 7) / 10) return 1;
    uint64_t diff = (kmer ^ (kmer >> 1)) & ((1ULL << (k - 1)) - 1ULL);
    int trans = __builtin_popcountll(diff);
    if (trans < 10 || trans > k - 8) return 1;
    return 0;
}

static void build_index(KmerIndex *idx, RawKmer *arr, uint64_t n, uint32_t max_occ_per_kmer) {
    if (n == 0) {
        idx->size = 16;
        idx->mask = 15;
        idx->tab = calloc(idx->size, sizeof(HTEntry));
        idx->occs = NULL;
        idx->n_occs = 0;
        return;
    }
    qsort(arr, n, sizeof(RawKmer), cmp_rawkmer);

    /* Count unique keys */
    uint64_t n_uniq = 0, n_kept_occs = 0;
    for (uint64_t i = 0; i < n; ) {
        uint64_t j = i + 1;
        while (j < n && arr[j].key == arr[i].key) j++;
        uint64_t cnt = j - i;
        if (cnt <= max_occ_per_kmer) {
            n_uniq++;
            n_kept_occs += cnt;
        }
        i = j;
    }

    uint64_t sz = 1024;
    while (sz < n_uniq * 2) sz <<= 1;
    idx->size = sz;
    idx->mask = sz - 1;
    idx->tab = calloc(sz, sizeof(HTEntry));
    idx->occs = malloc(n_kept_occs * sizeof(Occ));
    idx->n_occs = n_kept_occs;

    uint64_t occ_cur = 0;
    for (uint64_t i = 0; i < n; ) {
        uint64_t j = i + 1;
        while (j < n && arr[j].key == arr[i].key) j++;
        uint64_t cnt = j - i;
        if (cnt <= max_occ_per_kmer) {
            uint64_t key = arr[i].key;
            /* Avoid key == 0 sentinel by storing key ^ 0x9e3779b97f4a7c15ULL? No, occ_count==0 means empty! */
            uint64_t slot = mix64(key) & idx->mask;
            while (idx->tab[slot].occ_count != 0) slot = (slot + 1) & idx->mask;
            idx->tab[slot].key = key;
            idx->tab[slot].occ_start = (uint32_t)occ_cur;
            idx->tab[slot].occ_count = (uint32_t)cnt;
            for (uint64_t m = i; m < j; m++) {
                idx->occs[occ_cur].tid = arr[m].tid;
                idx->occs[occ_cur].pos = arr[m].pos;
                occ_cur++;
            }
        }
        i = j;
    }
    fprintf(stderr, "[index] raw=%llu uniq_kept=%llu occs=%llu table=%llu\n",
            (unsigned long long)n, (unsigned long long)n_uniq,
            (unsigned long long)n_kept_occs, (unsigned long long)sz);
}

static inline const HTEntry *ht_lookup(const KmerIndex *idx, uint64_t key) {
    uint64_t slot = mix64(key) & idx->mask;
    while (idx->tab[slot].occ_count != 0) {
        if (idx->tab[slot].key == key) return &idx->tab[slot];
        slot = (slot + 1) & idx->mask;
    }
    return NULL;
}

static void load_targets(const char *path, const char *forensic_prefix) {
    FILE *fp = fopen(path, "r");
    if (!fp) { perror(path); exit(1); }
    int cap = 4096;
    targets = calloc(cap, sizeof(Target));
    char *line = malloc(MAX_LINE);
    size_t seq_cap = 0, seq_len = 0;
    char *seq_buf = NULL;
    char cur_name[512] = "";

    while (fgets(line, MAX_LINE, fp)) {
        size_t l = strlen(line);
        while (l > 0 && (line[l-1] == '\n' || line[l-1] == '\r')) line[--l] = 0;
        if (l == 0) continue;
        if (line[0] == '>') {
            if (cur_name[0] && seq_len > 0) {
                if (n_targets == cap) {
                    cap *= 2;
                    targets = realloc(targets, cap * sizeof(Target));
                }
                Target *t = &targets[n_targets++];
                memset(t, 0, sizeof(Target));
                t->name = strdup(cur_name);
                t->seq = malloc(seq_len + 1);
                memcpy(t->seq, seq_buf, seq_len);
                t->seq[seq_len] = 0;
                t->len = (int)seq_len;
                t->cov31 = calloc(seq_len, 1);
                t->cov_ry = calloc(seq_len, 1);
                t->is_forensic = (forensic_prefix && strncmp(t->name, forensic_prefix, strlen(forensic_prefix)) == 0);
            }
            /* extract first token of header */
            char *p = line + 1;
            int k = 0;
            while (*p && !isspace((unsigned char)*p) && k < 510) cur_name[k++] = *p++;
            cur_name[k] = 0;
            seq_len = 0;
        } else {
            if (seq_len + l + 1 > seq_cap) {
                seq_cap = (seq_len + l + 1) * 2;
                seq_buf = realloc(seq_buf, seq_cap);
            }
            for (size_t i = 0; i < l; i++) seq_buf[seq_len++] = (char)toupper((unsigned char)line[i]);
        }
    }
    if (cur_name[0] && seq_len > 0) {
        if (n_targets == cap) {
            cap *= 2;
            targets = realloc(targets, cap * sizeof(Target));
        }
        Target *t = &targets[n_targets++];
        memset(t, 0, sizeof(Target));
        t->name = strdup(cur_name);
        t->seq = malloc(seq_len + 1);
        memcpy(t->seq, seq_buf, seq_len);
        t->seq[seq_len] = 0;
        t->len = (int)seq_len;
        t->cov31 = calloc(seq_len, 1);
        t->cov_ry = calloc(seq_len, 1);
        t->is_forensic = (forensic_prefix && strncmp(t->name, forensic_prefix, strlen(forensic_prefix)) == 0);
    }
    free(seq_buf);
    free(line);
    fclose(fp);
    fprintf(stderr, "[load] loaded %d targets\n", n_targets);
}

/* Ungapped alignment check around anchor (qpos on read, tpos on target, strand=0 fwd / 1 rc of read) */
typedef struct {
    int aln_len;
    int exact_matches;
    int transitions;
    int transversions;
    int t_start;
    int t_end;
} AlnRes;

static AlnRes extend_ungapped(const char *q, int qlen, int qpos, const char *t, int tlen, int tpos, int max_mm_drop) {
    /* Compare aligned diagonal d = tpos - qpos across overlap, finding best high-identity core window */
    int d = tpos - qpos;
    int qs = (d < 0) ? -d : 0;
    int qe = (tlen - d < qlen) ? (tlen - d) : qlen;
    /* Extend left from qpos allowing small local mismatches, stop at >2 mismatches in 6 bp */
    int left = qpos;
    int mm_run = 0;
    for (int i = qpos - 1; i >= qs; i--) {
        char qb = q[i], tb = t[i + d];
        if (qb == tb && nt2bit[(uint8_t)qb] < 4) {
            mm_run = 0;
            left = i;
        } else {
            mm_run++;
            if (mm_run > max_mm_drop) break;
        }
    }
    int right = qpos;
    mm_run = 0;
    for (int i = qpos; i < qe; i++) {
        char qb = q[i], tb = t[i + d];
        if (qb == tb && nt2bit[(uint8_t)qb] < 4) {
            mm_run = 0;
            right = i + 1;
        } else {
            mm_run++;
            if (mm_run > max_mm_drop) break;
        }
    }
    AlnRes r = {0, 0, 0, 0, left + d, right + d};
    r.aln_len = right - left;
    for (int i = left; i < right; i++) {
        uint8_t qb = nt2bit[(uint8_t)q[i]];
        uint8_t tb = nt2bit[(uint8_t)t[i + d]];
        if (qb < 4 && tb < 4) {
            if (qb == tb) r.exact_matches++;
            else if ((qb ^ tb) == 2) r.transitions++; /* A(0)<->G(2), C(1)<->T(3) */
            else r.transversions++;
        } else {
            r.transversions++;
        }
    }
    return r;
}

/* RY-space ungapped extension (allowing transitions freely, stopping on transversion cluster) */
static AlnRes extend_ry(const char *q, int qlen, int qpos, const char *t, int tlen, int tpos) {
    int d = tpos - qpos;
    int qs = (d < 0) ? -d : 0;
    int qe = (tlen - d < qlen) ? (tlen - d) : qlen;
    int left = qpos, tv_run = 0;
    for (int i = qpos - 1; i >= qs; i--) {
        uint8_t qr = nt2ry[(uint8_t)q[i]], tr = nt2ry[(uint8_t)t[i + d]];
        if (qr < 2 && tr < 2 && qr == tr) { tv_run = 0; left = i; }
        else { tv_run++; if (tv_run > 1) break; }
    }
    int right = qpos;
    tv_run = 0;
    for (int i = qpos; i < qe; i++) {
        uint8_t qr = nt2ry[(uint8_t)q[i]], tr = nt2ry[(uint8_t)t[i + d]];
        if (qr < 2 && tr < 2 && qr == tr) { tv_run = 0; right = i + 1; }
        else { tv_run++; if (tv_run > 1) break; }
    }
    AlnRes r = {0, 0, 0, 0, left + d, right + d};
    r.aln_len = right - left;
    for (int i = left; i < right; i++) {
        uint8_t qb = nt2bit[(uint8_t)q[i]];
        uint8_t tb = nt2bit[(uint8_t)t[i + d]];
        if (qb < 4 && tb < 4) {
            if (qb == tb) r.exact_matches++;
            else if ((qb ^ tb) == 2) r.transitions++;
            else r.transversions++;
        } else {
            r.transversions++;
        }
    }
    return r;
}

static double parse_ka(const char *hdr) {
    const char *p = strstr(hdr, "ka:f:");
    if (!p) return 1.0;
    double v = atof(p + 5);
    return (v > 0.0) ? v : 1.0;
}

static void process_read(
    uint64_t read_idx, const char *qid, const char *cur_hdr,
    const char *qseq, char *qrc, int qlen,
    const KmerIndex *idx31, const KmerIndex *idx25, const KmerIndex *idxRY,
    uint64_t *stamp31, uint64_t *stamp50, uint64_t *stampEx, uint64_t *stampRY, uint64_t *stampFor,
    FILE *ffor
) {
    if (qlen < K_EXON) return;
    double ka = parse_ka(cur_hdr);
    int rc_built = 0;

    const uint64_t mask31 = (1ULL << 62) - 1ULL;
    const uint64_t mask25 = (1ULL << 50) - 1ULL;
    const uint64_t maskRY = (1ULL << K_RY) - 1ULL;

    /* Helper lambda-like macro to lazily build qrc */
    #define ENSURE_RC() do { \
        if (!rc_built) { \
            for (int _i = 0; _i < qlen; _i++) qrc[_i] = (char)nt2rc[(uint8_t)qseq[qlen - 1 - _i]]; \
            qrc[qlen] = 0; \
            rc_built = 1; \
        } \
    } while(0)

    /* 1. Exact 31-mer scan */
    uint64_t f31 = 0, r31 = 0;
    int run = 0;
    for (int i = 0; i < qlen; i++) {
        uint8_t b = nt2bit[(uint8_t)qseq[i]];
        if (b < 4) {
            f31 = ((f31 << 2) | b) & mask31;
            r31 = (r31 >> 2) | ((uint64_t)(3 - b) << 60);
            run++;
            if (run >= K_EXACT) {
                uint64_t key = (f31 <= r31) ? f31 : r31;
                int q_is_fwd = (f31 <= r31) ? 1 : 0;
                const HTEntry *e = ht_lookup(idx31, key);
                if (e) {
                    int qpos = i - K_EXACT + 1;
                    for (uint32_t m = 0; m < e->occ_count; m++) {
                        Occ o = idx31->occs[e->occ_start + m];
                        uint32_t tid = o.tid;
                        int t_is_fwd = (o.pos >= 0) ? 1 : 0;
                        int tpos = t_is_fwd ? o.pos : (-o.pos - 1);
                        Target *t = &targets[tid];
                        for (int p = tpos; p < tpos + K_EXACT && p < t->len; p++) t->cov31[p] = 1;
                        if (stamp31[tid] != read_idx) {
                            stamp31[tid] = read_idx;
                            t->n_exact31++;
                            t->sum_ka31 += ka;
                            if (ka > t->max_ka31) t->max_ka31 = ka;

                            /* Check ungapped alignment around this anchor */
                            const char *q_use;
                            int qp_use;
                            if (q_is_fwd == t_is_fwd) {
                                q_use = qseq;
                                qp_use = qpos;
                            } else {
                                ENSURE_RC();
                                q_use = qrc;
                                qp_use = qlen - (qpos + K_EXACT);
                            }
                            AlnRes aln = extend_ungapped(q_use, qlen, qp_use, t->seq, t->len, tpos, 2);
                            double id = (aln.aln_len > 0) ? (double)aln.exact_matches / (double)aln.aln_len : 0.0;
                            t->wsum_ka31 += ka * (double)aln.aln_len;
                            t->total_match_bp31 += (uint64_t)aln.aln_len;
                            int min_strict = (qlen < 50) ? qlen - 2 : 50;
                            if (aln.aln_len >= min_strict && id >= 0.94 && stamp50[tid] != read_idx) {
                                stamp50[tid] = read_idx;
                                t->n_strict50++;
                            }
                            if (aln.aln_len >= 30 && (aln.transitions + aln.transversions) <= 1 && stampEx[tid] != read_idx) {
                                stampEx[tid] = read_idx;
                                t->n_exon30++;
                                t->sum_ka_exon30 += ka;
                            }
                            if (t->is_forensic && stampFor[tid] != read_idx) {
                                stampFor[tid] = read_idx;
                                fprintf(ffor, "%s\t%s\t%d\t%.3f\texact31\t%d\t%.4f\t%d\t%d\t%d\t%d\t%.500s\n",
                                        t->name, qid, qlen, ka, aln.aln_len, id,
                                        aln.transitions, aln.transversions, aln.t_start, aln.t_end, qseq);
                            }
                        }
                    }
                }
            }
        } else {
            f31 = r31 = 0; run = 0;
        }
    }

    /* 2. Exon-seed 25-mer scan (catches 25-30 bp exons missed by 31-mers) */
    uint64_t f25 = 0, r25 = 0;
    run = 0;
    for (int i = 0; i < qlen; i++) {
        uint8_t b = nt2bit[(uint8_t)qseq[i]];
        if (b < 4) {
            f25 = ((f25 << 2) | b) & mask25;
            r25 = (r25 >> 2) | ((uint64_t)(3 - b) << 48);
            run++;
            if (run >= K_EXON) {
                uint64_t key = (f25 <= r25) ? f25 : r25;
                int q_is_fwd = (f25 <= r25) ? 1 : 0;
                const HTEntry *e = ht_lookup(idx25, key);
                if (e) {
                    int qpos = i - K_EXON + 1;
                    for (uint32_t m = 0; m < e->occ_count; m++) {
                        Occ o = idx25->occs[e->occ_start + m];
                        uint32_t tid = o.tid;
                        if (stampEx[tid] == read_idx) continue;
                        int t_is_fwd = (o.pos >= 0) ? 1 : 0;
                        int tpos = t_is_fwd ? o.pos : (-o.pos - 1);
                        Target *t = &targets[tid];
                        const char *q_use;
                        int qp_use;
                        if (q_is_fwd == t_is_fwd) {
                            q_use = qseq; qp_use = qpos;
                        } else {
                            ENSURE_RC();
                            q_use = qrc; qp_use = qlen - (qpos + K_EXON);
                        }
                        AlnRes aln = extend_ungapped(q_use, qlen, qp_use, t->seq, t->len, tpos, 1);
                        if (aln.aln_len >= 30 && (aln.transitions + aln.transversions) <= 1) {
                            stampEx[tid] = read_idx;
                            t->n_exon30++;
                            t->sum_ka_exon30 += ka;
                            if (t->is_forensic && stampFor[tid] != read_idx) {
                                stampFor[tid] = read_idx;
                                double id = (double)aln.exact_matches / (double)aln.aln_len;
                                fprintf(ffor, "%s\t%s\t%d\t%.3f\texon30\t%d\t%.4f\t%d\t%d\t%d\t%d\t%.500s\n",
                                        t->name, qid, qlen, ka, aln.aln_len, id,
                                        aln.transitions, aln.transversions, aln.t_start, aln.t_end, qseq);
                            }
                        }
                    }
                }
            }
        } else {
            f25 = r25 = 0; run = 0;
        }
    }

    /* 3. RY 41-mer transition-tolerant scan (RNA-editing aware) */
    if (qlen >= 45) {
        uint64_t fRY = 0, rRY = 0;
        run = 0;
        for (int i = 0; i < qlen; i++) {
            uint8_t b = nt2ry[(uint8_t)qseq[i]];
            if (b < 2) {
                fRY = ((fRY << 1) | b) & maskRY;
                rRY = (rRY >> 1) | ((uint64_t)(1 - b) << (K_RY - 1));
                run++;
                if (run >= K_RY) {
                    uint64_t key = (fRY <= rRY) ? fRY : rRY;
                    int q_is_fwd = (fRY <= rRY) ? 1 : 0;
                    const HTEntry *e = ht_lookup(idxRY, key);
                    if (e) {
                        int qpos = i - K_RY + 1;
                        for (uint32_t m = 0; m < e->occ_count; m++) {
                            Occ o = idxRY->occs[e->occ_start + m];
                            uint32_t tid = o.tid;
                            if (stampRY[tid] == read_idx) continue;
                            int t_is_fwd = (o.pos >= 0) ? 1 : 0;
                            int tpos = t_is_fwd ? o.pos : (-o.pos - 1);
                            Target *t = &targets[tid];
                            const char *q_use;
                            int qp_use;
                            if (q_is_fwd == t_is_fwd) {
                                q_use = qseq; qp_use = qpos;
                            } else {
                                ENSURE_RC();
                                q_use = qrc; qp_use = qlen - (qpos + K_RY);
                            }
                            AlnRes aln = extend_ry(q_use, qlen, qp_use, t->seq, t->len, tpos);
                            double id = (aln.aln_len > 0) ? (double)aln.exact_matches / (double)aln.aln_len : 0.0;
                            if (aln.aln_len >= 45 && aln.transversions <= 1 && id >= 0.80) {
                                stampRY[tid] = read_idx;
                                t->n_ry45++;
                                t->sum_ka_ry45 += ka;
                                for (int p = aln.t_start; p < aln.t_end && p < t->len; p++) {
                                    if (p >= 0) t->cov_ry[p] = 1;
                                }
                                if (t->is_forensic && stampFor[tid] != read_idx) {
                                    stampFor[tid] = read_idx;
                                    fprintf(ffor, "%s\t%s\t%d\t%.3f\try45_edit\t%d\t%.4f\t%d\t%d\t%d\t%d\t%.500s\n",
                                            t->name, qid, qlen, ka, aln.aln_len, id,
                                            aln.transitions, aln.transversions, aln.t_start, aln.t_end, qseq);
                                }
                            }
                        }
                    }
                }
            } else {
                fRY = rRY = 0; run = 0;
            }
        }
    }
    #undef ENSURE_RC
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s <targets.fna> <summary.tsv> <forensic.tsv> [forensic_prefix]\n", argv[0]);
        return 1;
    }
    init_tables();
    const char *forensic_prefix = (argc >= 5) ? argv[4] : "SEG_";
    load_targets(argv[1], forensic_prefix);

    uint64_t total_bp = 0;
    for (int i = 0; i < n_targets; i++) total_bp += targets[i].len;

    RawKmer *arr31 = malloc((total_bp + 1) * sizeof(RawKmer));
    RawKmer *arr25 = malloc((total_bp / 4 + n_targets + 1) * sizeof(RawKmer));
    RawKmer *arrRY = malloc((total_bp / 3 + n_targets + 1) * sizeof(RawKmer));
    uint64_t n31 = 0, n25 = 0, nRY = 0;

    const uint64_t mask31 = (1ULL << 62) - 1ULL;
    const uint64_t mask25 = (1ULL << 50) - 1ULL;
    const uint64_t maskRY = (1ULL << K_RY) - 1ULL;

    for (int tid = 0; tid < n_targets; tid++) {
        const char *s = targets[tid].seq;
        int len = targets[tid].len;

        uint64_t f31 = 0, r31 = 0;
        int run = 0;
        for (int i = 0; i < len; i++) {
            uint8_t b = nt2bit[(uint8_t)s[i]];
            if (b < 4) {
                f31 = ((f31 << 2) | b) & mask31;
                r31 = (r31 >> 2) | ((uint64_t)(3 - b) << 60);
                run++;
                if (run >= K_EXACT) {
                    int pos = i - K_EXACT + 1;
                    if (!is_low_complexity_nt(s + pos, K_EXACT)) {
                        if (f31 <= r31) arr31[n31++] = (RawKmer){f31, (uint32_t)tid, pos};
                        else arr31[n31++] = (RawKmer){r31, (uint32_t)tid, -(pos + 1)};
                    }
                }
            } else { f31 = r31 = 0; run = 0; }
        }

        uint64_t f25 = 0, r25 = 0;
        run = 0;
        for (int i = 0; i < len; i++) {
            uint8_t b = nt2bit[(uint8_t)s[i]];
            if (b < 4) {
                f25 = ((f25 << 2) | b) & mask25;
                r25 = (r25 >> 2) | ((uint64_t)(3 - b) << 48);
                run++;
                if (run >= K_EXON) {
                    int pos = i - K_EXON + 1;
                    if ((pos & 3) == 0 && !is_low_complexity_nt(s + pos, K_EXON)) {
                        if (f25 <= r25) arr25[n25++] = (RawKmer){f25, (uint32_t)tid, pos};
                        else arr25[n25++] = (RawKmer){r25, (uint32_t)tid, -(pos + 1)};
                    }
                }
            } else { f25 = r25 = 0; run = 0; }
        }

        uint64_t fRY = 0, rRY = 0;
        run = 0;
        for (int i = 0; i < len; i++) {
            uint8_t b = nt2ry[(uint8_t)s[i]];
            if (b < 2) {
                fRY = ((fRY << 1) | b) & maskRY;
                rRY = (rRY >> 1) | ((uint64_t)(1 - b) << (K_RY - 1));
                run++;
                if (run >= K_RY) {
                    int pos = i - K_RY + 1;
                    if ((pos % 3) == 0 && !is_low_complexity_ry(fRY, K_RY) && !is_low_complexity_nt(s + pos, K_RY)) {
                        if (fRY <= rRY) arrRY[nRY++] = (RawKmer){fRY, (uint32_t)tid, pos};
                        else arrRY[nRY++] = (RawKmer){rRY, (uint32_t)tid, -(pos + 1)};
                    }
                }
            } else { fRY = rRY = 0; run = 0; }
        }
    }

    KmerIndex idx31, idx25, idxRY;
    build_index(&idx31, arr31, n31, 64);
    build_index(&idx25, arr25, n25, 64);
    build_index(&idxRY, arrRY, nRY, 64);
    free(arr31); free(arr25); free(arrRY);

    FILE *ffor = fopen(argv[3], "w");
    if (!ffor) { perror(argv[3]); return 1; }
    fprintf(ffor, "target\tdna_id\tdna_len\tdna_ka\tmode\taln_len\texact_id\ttransitions\ttransversions\tt_start\tt_end\tdna_seq\n");

    uint64_t *stamp31 = calloc(n_targets, sizeof(uint64_t));
    uint64_t *stamp50 = calloc(n_targets, sizeof(uint64_t));
    uint64_t *stampEx = calloc(n_targets, sizeof(uint64_t));
    uint64_t *stampRY = calloc(n_targets, sizeof(uint64_t));
    uint64_t *stampFor = calloc(n_targets, sizeof(uint64_t));

    char *line = malloc(MAX_LINE);
    size_t qcap = 65536;
    char *qseq = malloc(qcap);
    char *qrc = malloc(qcap);
    char cur_hdr[1024] = "";
    char qid[256] = "";
    uint64_t n_reads = 0, total_dna_bp = 0;

    int first_ch = fgetc(stdin);
    if (first_ch == EOF) { fprintf(stderr, "Empty stdin!\n"); return 1; }
    ungetc(first_ch, stdin);
    int is_fastq = (first_ch == '@') ? 1 : 0;
    fprintf(stderr, "[scan] streaming %s from stdin...\n", is_fastq ? "FASTQ" : "FASTA");

    if (is_fastq) {
        while (fgets(line, MAX_LINE, stdin)) {
            if (line[0] != '@') continue;
            strncpy(cur_hdr, line + 1, sizeof(cur_hdr) - 1);
            cur_hdr[sizeof(cur_hdr) - 1] = 0;
            int k = 0; char *p = cur_hdr;
            while (*p && !isspace((unsigned char)*p) && k < 250) qid[k++] = *p++;
            qid[k] = 0;
            if (!fgets(line, MAX_LINE, stdin)) break;
            size_t qlen = strlen(line);
            while (qlen > 0 && (line[qlen-1] == '\n' || line[qlen-1] == '\r')) qlen--;
            if (qlen + 1 > qcap) { qcap = (qlen + 1) * 2; qseq = realloc(qseq, qcap); qrc = realloc(qrc, qcap); }
            for (size_t i = 0; i < qlen; i++) qseq[i] = (char)toupper((unsigned char)line[i]);
            qseq[qlen] = 0;
            if (!fgets(line, MAX_LINE, stdin)) break;
            if (!fgets(line, MAX_LINE, stdin)) break;
            n_reads++;
            total_dna_bp += qlen;
            process_read(n_reads, qid, cur_hdr, qseq, qrc, (int)qlen,
                         &idx31, &idx25, &idxRY, stamp31, stamp50, stampEx, stampRY, stampFor, ffor);
            if ((n_reads % 5000000ULL) == 0) {
                fprintf(stderr, "[scan] %lluM reads, %.2f Gb scanned...\n",
                        (unsigned long long)(n_reads / 1000000ULL), (double)total_dna_bp / 1e9);
            }
        }
    } else {
        size_t qlen = 0;
        int have_hdr = 0;
        while (fgets(line, MAX_LINE, stdin)) {
            size_t l = strlen(line);
            while (l > 0 && (line[l-1] == '\n' || line[l-1] == '\r')) line[--l] = 0;
            if (l == 0) continue;
            if (line[0] == '>') {
                if (have_hdr && qlen > 0) {
                    qseq[qlen] = 0;
                    n_reads++;
                    total_dna_bp += qlen;
                    process_read(n_reads, qid, cur_hdr, qseq, qrc, (int)qlen,
                                 &idx31, &idx25, &idxRY, stamp31, stamp50, stampEx, stampRY, stampFor, ffor);
                    if ((n_reads % 2000000ULL) == 0) {
                        fprintf(stderr, "[scan] %lluM seqs, %.2f Gb scanned...\n",
                                (unsigned long long)(n_reads / 1000000ULL), (double)total_dna_bp / 1e9);
                    }
                }
                strncpy(cur_hdr, line + 1, sizeof(cur_hdr) - 1);
                cur_hdr[sizeof(cur_hdr) - 1] = 0;
                int k = 0; char *p = cur_hdr;
                while (*p && !isspace((unsigned char)*p) && k < 250) qid[k++] = *p++;
                qid[k] = 0;
                qlen = 0;
                have_hdr = 1;
            } else {
                if (qlen + l + 1 > qcap) { qcap = (qlen + l + 1) * 2; qseq = realloc(qseq, qcap); qrc = realloc(qrc, qcap); }
                for (size_t i = 0; i < l; i++) qseq[qlen++] = (char)toupper((unsigned char)line[i]);
            }
        }
        if (have_hdr && qlen > 0) {
            qseq[qlen] = 0;
            n_reads++;
            total_dna_bp += qlen;
            process_read(n_reads, qid, cur_hdr, qseq, qrc, (int)qlen,
                         &idx31, &idx25, &idxRY, stamp31, stamp50, stampEx, stampRY, stampFor, ffor);
        }
    }

    fprintf(stderr, "[done] scanned %llu DNA seqs (%.3f Gb)\n",
            (unsigned long long)n_reads, (double)total_dna_bp / 1e9);

    FILE *fout = fopen(argv[2], "w");
    if (!fout) { perror(argv[2]); return 1; }
    fprintf(fout, "target\tlen\tn_exact31\tn_strict50\tn_exon30\tn_ry45\tsum_ka31\tmax_ka31\tsum_ka_exon30\tsum_ka_ry45\twmean_ka31\tbp_cov31\tfrac_cov31\tbp_cov_ry\tfrac_cov_ry\n");
    for (int i = 0; i < n_targets; i++) {
        Target *t = &targets[i];
        int cov31 = 0, covry = 0;
        for (int p = 0; p < t->len; p++) { cov31 += t->cov31[p]; covry += t->cov_ry[p]; }
        double wmean = (t->total_match_bp31 > 0) ? (t->wsum_ka31 / (double)t->total_match_bp31) : 0.0;
        fprintf(fout, "%s\t%d\t%llu\t%llu\t%llu\t%llu\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%d\t%.4f\t%d\t%.4f\n",
                t->name, t->len,
                (unsigned long long)t->n_exact31, (unsigned long long)t->n_strict50,
                (unsigned long long)t->n_exon30, (unsigned long long)t->n_ry45,
                t->sum_ka31, t->max_ka31, t->sum_ka_exon30, t->sum_ka_ry45, wmean,
                cov31, (double)cov31 / (double)t->len,
                covry, (double)covry / (double)t->len);
    }
    fclose(fout);
    fclose(ffor);
    return 0;
}
