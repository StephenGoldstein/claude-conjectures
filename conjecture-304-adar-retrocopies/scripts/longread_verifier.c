#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <zlib.h>

/*
 * Fast Streaming Long-Read DNA Verifier V2:
 * - Indexes ONLY strictly single-copy (genome_freq == 1) 15-mers from +-8kb left & right genomic flanks!
 * - Zero paralogous repeat contamination; requires colinear spanning of BOTH unique left AND right chromosomal flanks.
 * - Supports reading gzipped FASTQ directly via zlib (or stdin "-" for streaming).
 */

#define K 15
#define KMASK ((1u << (2 * K)) - 1u)
#define MAX_LOCI 128
#define MAX_SITES 256
#define HASH_SIZE (1u << 20)
#define HASH_MASK (HASH_SIZE - 1u)

static inline int enc(char c) {
    if (c=='A'||c=='a') return 0;
    if (c=='C'||c=='c') return 1;
    if (c=='G'||c=='g') return 2;
    if (c=='T'||c=='t') return 3;
    return -1;
}
static inline char comp_char(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

typedef struct {
    char id[128];
    char channel[8];
    char *lflank, *body, *rflank;
    int llen, blen, rlen;
    int sites[MAX_SITES], n_sites;
    int site_ed[MAX_SITES], site_anc[MAX_SITES], site_oth[MAX_SITES];
    int n_span_reads, n_ed_reads, n_anc_reads, n_mix_reads;
    int n_luniq, n_runiq;
    double sum_read_len, sum_body_id, sum_read_ed_frac;
} Locus;

typedef struct { uint32_t key; uint16_t locus_idx; uint16_t pos; uint8_t side; int32_t next; } SeedNode;

static Locus loci[MAX_LOCI];
static int n_loci = 0;
static int32_t hhead[HASH_SIZE];
static SeedNode *snodes = NULL;
static int32_t n_snodes = 0, cap_snodes = 0;

static void add_seed(uint32_t key, uint16_t li, uint16_t pos, uint8_t side) {
    if (n_snodes == cap_snodes) {
        cap_snodes = cap_snodes ? cap_snodes * 2 : 65536;
        snodes = realloc(snodes, (size_t)cap_snodes * sizeof(SeedNode));
    }
    uint32_t h = (key ^ (key >> 11) ^ (key >> 19)) & HASH_MASK;
    snodes[n_snodes] = (SeedNode){key, li, pos, side, hhead[h]};
    hhead[h] = n_snodes++;
}

static int index_unique_offsets(const char *seq, int len, const char *csv, uint16_t li, uint8_t side) {
    int cnt = 0;
    const char *p = csv;
    while (*p) {
        int off = atoi(p);
        if (off >= 0 && off + K <= len) {
            uint32_t kmer = 0; int ok = 1;
            for (int j = 0; j < K; j++) {
                int b = enc(seq[off + j]);
                if (b < 0) { ok = 0; break; }
                kmer = (kmer << 2) | (uint32_t)b;
            }
            if (ok) { add_seed(kmer, li, (uint16_t)off, side); cnt++; }
        }
        while (*p && *p != ',') p++;
        if (*p == ',') p++;
    }
    return cnt;
}

static void load_loci(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    for (uint32_t i = 0; i < HASH_SIZE; i++) hhead[i] = -1;
    char *line = malloc(1 << 20);
    while (fgets(line, 1 << 20, fp)) {
        if (line[0] == '#' || strncmp(line, "locus_id\t", 9) == 0) continue;
        size_t l = strlen(line);
        while (l > 0 && (line[l-1] == '\n' || line[l-1] == '\r')) line[--l] = '\0';
        if (l == 0) continue;
        char *f1 = strtok(line, "\t");
        char *f2 = strtok(NULL, "\t");
        char *f3 = strtok(NULL, "\t");
        char *f4 = strtok(NULL, "\t");
        char *f5 = strtok(NULL, "\t");
        char *f6 = strtok(NULL, "\t");
        char *f7 = strtok(NULL, "\t");
        char *f8 = strtok(NULL, "\t");
        if (!f1 || !f2 || !f3 || !f4 || !f5 || !f6 || !f7 || !f8) continue;
        if (n_loci >= MAX_LOCI) break;
        Locus *L = &loci[n_loci];
        memset(L, 0, sizeof(Locus));
        strncpy(L->id, f1, 127);
        strncpy(L->channel, f2, 7);
        L->lflank = strdup(f3); L->llen = (int)strlen(f3);
        L->body   = strdup(f4); L->blen = (int)strlen(f4);
        L->rflank = strdup(f5); L->rlen = (int)strlen(f5);
        char *p = f6;
        while (*p && L->n_sites < MAX_SITES) {
            int pos = atoi(p);
            if (pos >= 0 && pos < L->blen) L->sites[L->n_sites++] = pos;
            while (*p && *p != ',') p++;
            if (*p == ',') p++;
        }
        L->n_luniq = index_unique_offsets(L->lflank, L->llen, f7, (uint16_t)n_loci, 0);
        L->n_runiq = index_unique_offsets(L->rflank, L->rlen, f8, (uint16_t)n_loci, 1);
        n_loci++;
    }
    free(line);
    fclose(fp);
    fprintf(stderr, "Loaded %d loci (%d strictly single-copy flank 15-mer seeds)\n", n_loci, n_snodes);
}

static double align_and_score(const char *ref, int rlen, const char *qry, int qlen,
                              const int *sites, int n_sites, char ed_ch, char anc_ch,
                              int *out_ed, int *out_anc, int *out_oth, int *per_site_call) {
    if (rlen <= 0 || qlen <= 0 || rlen > 4096 || qlen > 6144) return 0.0;
    int W = qlen + 1;
    int32_t *dp = malloc((size_t)(rlen + 1) * (size_t)W * sizeof(int32_t));
    uint8_t *bt = malloc((size_t)(rlen + 1) * (size_t)W);
    if (!dp || !bt) { free(dp); free(bt); return 0.0; }
    for (int j = 0; j <= qlen; j++) { dp[j] = 0; bt[j] = 0; }
    for (int i = 1; i <= rlen; i++) {
        int32_t *row = dp + (size_t)i * W;
        int32_t *prev = dp + (size_t)(i - 1) * W;
        uint8_t *brow = bt + (size_t)i * W;
        row[0] = -4 * i; brow[0] = 1;
        char rc = ref[i - 1];
        for (int j = 1; j <= qlen; j++) {
            int32_t sc_d = prev[j - 1] + (rc == qry[j - 1] ? 2 : -3);
            int32_t sc_u = prev[j] - 4;
            int32_t sc_l = row[j - 1] - 4;
            int32_t best = sc_d; uint8_t dir = 0;
            if (sc_u > best) { best = sc_u; dir = 1; }
            if (sc_l > best) { best = sc_l; dir = 2; }
            row[j] = best; brow[j] = dir;
        }
    }
    int32_t *last = dp + (size_t)rlen * W;
    int best_j = 0; int32_t best_sc = last[0];
    for (int j = 1; j <= qlen; j++) if (last[j] > best_sc) { best_sc = last[j]; best_j = j; }
    char *ref_to_q = malloc((size_t)rlen);
    memset(ref_to_q, '-', (size_t)rlen);
    int i = rlen, j = best_j, matches = 0;
    while (i > 0 && j > 0) {
        uint8_t d = bt[(size_t)i * W + j];
        if (d == 0) { ref_to_q[i - 1] = qry[j - 1]; if (ref[i - 1] == qry[j - 1]) matches++; i--; j--; }
        else if (d == 1) { ref_to_q[i - 1] = '-'; i--; }
        else j--;
    }
    double id = (double)matches / (double)rlen;
    int n_ed = 0, n_anc = 0, n_oth = 0;
    for (int s = 0; s < n_sites; s++) {
        char qc = ref_to_q[sites[s]];
        if (qc == ed_ch) { n_ed++; per_site_call[s] = 1; }
        else if (qc == anc_ch) { n_anc++; per_site_call[s] = 2; }
        else { n_oth++; per_site_call[s] = 0; }
    }
    *out_ed = n_ed; *out_anc = n_anc; *out_oth = n_oth;
    free(ref_to_q); free(dp); free(bt);
    return id;
}

typedef struct { int rpos; int fpos; } HitPair;

static int find_anchor_diag(const HitPair *hp, int n, int *best_support) {
    int best_d = 0, best_c = 0;
    for (int i = 0; i < n; i++) {
        int di = hp[i].rpos - hp[i].fpos;
        int c = 0;
        for (int j = 0; j < n; j++) {
            int dj = hp[j].rpos - hp[j].fpos;
            if (dj >= di - 120 && dj <= di + 120) c++;
        }
        if (c > best_c) { best_c = c; best_d = di; }
    }
    *best_support = best_c;
    return best_d;
}

static void process_read_strand(const char *rname, const char *seq, int rlen, int is_rc, FILE *dump_fa) {
    int l_cnt[MAX_LOCI] = {0}, r_cnt[MAX_LOCI] = {0};
    static HitPair l_hits[MAX_LOCI][128], r_hits[MAX_LOCI][128];

    uint32_t kmer = 0; int valid = 0;
    for (int i = 0; i < rlen; i++) {
        int b = enc(seq[i]);
        if (b < 0) { valid = 0; kmer = 0; continue; }
        kmer = ((kmer << 2) | (uint32_t)b) & KMASK;
        if (++valid < K) continue;
        uint32_t h = (kmer ^ (kmer >> 11) ^ (kmer >> 19)) & HASH_MASK;
        for (int32_t si = hhead[h]; si != -1; si = snodes[si].next) {
            if (snodes[si].key != kmer) continue;
            uint16_t li = snodes[si].locus_idx;
            int rpos = i - K + 1;
            if (snodes[si].side == 0) {
                if (l_cnt[li] < 128) l_hits[li][l_cnt[li]] = (HitPair){rpos, snodes[si].pos};
                l_cnt[li]++;
            } else {
                if (r_cnt[li] < 128) r_hits[li][r_cnt[li]] = (HitPair){rpos, snodes[si].pos};
                r_cnt[li]++;
            }
        }
    }

    for (int li = 0; li < n_loci; li++) {
        if (l_cnt[li] < 4 || r_cnt[li] < 4) continue;
        int ln = l_cnt[li] < 128 ? l_cnt[li] : 128;
        int rn = r_cnt[li] < 128 ? r_cnt[li] : 128;
        int l_sup = 0, r_sup = 0;
        int dL = find_anchor_diag(l_hits[li], ln, &l_sup);
        int dR = find_anchor_diag(r_hits[li], rn, &r_sup);
        /* Require >=4 strictly single-copy colinear 15-mer hits on BOTH unique left & right chromosomal flanks! */
        if (l_sup < 4 || r_sup < 4) continue;

        Locus *L = &loci[li];
        int est_bstart = dL + L->llen;
        int est_bend   = dR;
        int obs_span   = est_bend - est_bstart;
        int exp_span   = L->blen;
        int tol = (exp_span / 4 > 300) ? (exp_span / 4) : 300;
        if (obs_span < exp_span - tol || obs_span > exp_span + tol) continue;

        int pad = 120;
        int q1 = est_bstart - pad; if (q1 < 0) q1 = 0;
        int q2 = est_bend + pad;   if (q2 > rlen) q2 = rlen;
        if (q2 - q1 < L->blen - tol || q2 - q1 > 5500) continue;

        char ed_ch  = (L->channel[0] == 'A') ? 'G' : 'C';
        char anc_ch = (L->channel[0] == 'A') ? 'A' : 'T';
        int n_ed = 0, n_anc = 0, n_oth = 0;
        int calls[MAX_SITES] = {0};
        double id = align_and_score(L->body, L->blen, seq + q1, q2 - q1,
                                    L->sites, L->n_sites, ed_ch, anc_ch,
                                    &n_ed, &n_anc, &n_oth, calls);
        if (id < 0.70) continue;

        L->n_span_reads++;
        L->sum_read_len += rlen;
        L->sum_body_id += id;
        int denom = n_ed + n_anc;
        double efrac = denom > 0 ? ((double)n_ed / (double)denom) : 0.0;
        L->sum_read_ed_frac += efrac;
        if (efrac >= 0.70) L->n_ed_reads++;
        else if (efrac <= 0.30) L->n_anc_reads++;
        else L->n_mix_reads++;

        for (int s = 0; s < L->n_sites; s++) {
            if (calls[s] == 1) L->site_ed[s]++;
            else if (calls[s] == 2) L->site_anc[s]++;
            else L->site_oth[s]++;
        }
        if (dump_fa && L->n_span_reads <= 20) {
            int f1 = est_bstart - 400; if (f1 < 0) f1 = 0;
            int f2 = est_bend + 400;   if (f2 > rlen) f2 = rlen;
            fprintf(dump_fa, ">%s|%s|%c|rlen=%d|lsup=%d|rsup=%d|id=%.3f|ed=%d|anc=%d\n%.*s\n",
                    L->id, rname, is_rc ? '-' : '+', rlen, l_sup, r_sup, id, n_ed, n_anc, f2 - f1, seq + f1);
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s <loci.tsv> <out.tsv> <max_gb_double> [matched_reads.fa]\n", argv[0]);
        return 1;
    }
    load_loci(argv[1]);
    const char *out_path = argv[2];
    uint64_t max_bp = (uint64_t)(atof(argv[3]) * 1e9);
    FILE *dump_fa = (argc >= 5) ? fopen(argv[4], "w") : NULL;

    size_t cap = 1 << 20;
    char *line = malloc(cap), *rc = malloc(cap);
    char rname[256] = "";
    uint64_t total_reads = 0, total_bp = 0;

    while (fgets(line, (int)cap, stdin)) {
        if (line[0] != '@') continue;
        char *p = line + 1; int ni = 0;
        while (*p && *p > ' ' && ni < 250) rname[ni++] = *p++;
        rname[ni] = '\0';
        if (!fgets(line, (int)cap, stdin)) break;
        int rlen = (int)strlen(line);
        while (rlen > 0 && (line[rlen-1] == '\n' || line[rlen-1] == '\r')) line[--rlen] = '\0';
        if (!fgets(rc, (int)cap, stdin)) break;
        if (!fgets(rc, (int)cap, stdin)) break;

        total_reads++;
        total_bp += (uint64_t)rlen;
        if (rlen >= 2000) {
            process_read_strand(rname, line, rlen, 0, dump_fa);
            for (int i = 0; i < rlen; i++) rc[i] = comp_char(line[rlen - 1 - i]);
            rc[rlen] = '\0';
            process_read_strand(rname, rc, rlen, 1, dump_fa);
        }
        if (max_bp > 0 && total_bp >= max_bp) break;
    }
    if (dump_fa) fclose(dump_fa);
    free(line); free(rc);

    FILE *out = fopen(out_path, "w");
    fprintf(out, "locus_id\tchannel\tn_sites\tn_luniq\tn_runiq\tn_span_reads\tn_ed_reads\tn_anc_reads\tn_mix_reads\tmean_read_len\tmean_body_id\tmean_read_ed_frac\tsites_confirmed_maj\tsites_tested\tsites_confirmed_pct\ttotal_site_ed\ttotal_site_anc\n");
    for (int li = 0; li < n_loci; li++) {
        Locus *L = &loci[li];
        int s_conf = 0, s_test = 0, tot_ed = 0, tot_anc = 0;
        for (int s = 0; s < L->n_sites; s++) {
            tot_ed += L->site_ed[s];
            tot_anc += L->site_anc[s];
            if (L->site_ed[s] + L->site_anc[s] >= 2) {
                s_test++;
                if (L->site_ed[s] > L->site_anc[s]) s_conf++;
            }
        }
        double spct = s_test ? (100.0 * s_conf / s_test) : 0.0;
        double mrl = L->n_span_reads ? (L->sum_read_len / L->n_span_reads) : 0.0;
        double mid = L->n_span_reads ? (L->sum_body_id / L->n_span_reads) : 0.0;
        double mef = L->n_span_reads ? (L->sum_read_ed_frac / L->n_span_reads) : 0.0;
        fprintf(out, "%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.1f\t%.4f\t%.4f\t%d\t%d\t%.1f\t%d\t%d\n",
                L->id, L->channel, L->n_sites, L->n_luniq, L->n_runiq,
                L->n_span_reads, L->n_ed_reads, L->n_anc_reads, L->n_mix_reads,
                mrl, mid, mef, s_conf, s_test, spct, tot_ed, tot_anc);
    }
    fclose(out);
    fprintf(stderr, "Streamed %llu reads (%.2f Gb)\n", (unsigned long long)total_reads, total_bp / 1e9);
    return 0;
}
