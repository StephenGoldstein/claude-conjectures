#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <zlib.h>

// Ultra-sensitive, 1.05 GiB peak RAM, 4-pass whole-genome young-insertion & source-locus engine.
// Pass 1: Stream asmB.fna.gz -> 2^27-slot (1.0 GiB) unique 21-mer index (1/32 sampling, load ~0.48).
// Pass 2: Stream asmA.fna.gz -> collect ALL empty-site insertion candidates (160..16000 bp) -> free 1.0 GiB ht!
// Pass 3: Stream asmB.fna.gz -> fetch empty-site slices -> indel-tolerant 12-mer breakpoint refinement ->
//         keep clean RNA (TSD>=7 + single polyA>=8) AND clean DNA (TSD<7, no polyA, |gap|<=15) insertions!
// Pass 4: Index EVERY 4th 19-mer of all clean RNA/DNA insertions -> stream asmB.fna.gz ONCE ->
//         mask high-copy repeats (>60 hits), trace exact best source locus in B, AND extract source sequence (+-1800 bp)!

#define K 21
#define KMASK ((1ULL << (2*K)) - 1ULL)
#define SAMPLE_MASK 63ULL  // 1 in 32 -> ~65M entries in 2^27=134M slots (load=0.48, 1.0 GiB!)
#define HT_BITS 26
#define HT_SIZE (1ULL << HT_BITS)
#define HT_MASK (HT_SIZE - 1ULL)
#define MULTI_POS 0xFFFFFFFFULL

#define SK 19
#define SKMASK ((1ULL << (2*SK)) - 1ULL)

static inline int base2i(char c) {
    switch(c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}
static const char I2B[6] = "ACGTNN";

static inline uint64_t hash64(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31; return x;
}

typedef struct { char name[128]; uint64_t off; uint32_t len; } Contig;
typedef struct { Contig *ctgs; int nctgs, cap; uint64_t total_len; } ContigMap;

static int find_ctg(const ContigMap *cm, uint64_t pos) {
    int lo = 0, hi = cm->nctgs - 1;
    while (lo <= hi) {
        int mid = (lo + hi) >> 1;
        if (pos < cm->ctgs[mid].off) hi = mid - 1;
        else if (pos >= cm->ctgs[mid].off + cm->ctgs[mid].len) lo = mid + 1;
        else return mid;
    }
    return -1;
}

static inline void ht_insert(uint64_t *ht, uint64_t h, uint32_t pos, uint8_t st) {
    uint64_t s = (h >> 6) & HT_MASK;
    uint64_t tag = (h >> 33) & 0x7FFFFFFFULL;
    if (tag == 0) tag = 1;
    for (;;) {
        uint64_t v = ht[s];
        if (v == 0) { ht[s] = (tag << 33) | ((uint64_t)st << 32) | (uint64_t)pos; return; }
        if ((v >> 33) == tag) {
            if ((v & 0xFFFFFFFFULL) != MULTI_POS) ht[s] = (tag << 33) | MULTI_POS;
            return;
        }
        s = (s + 1) & HT_MASK;
    }
}

static inline int ht_lookup(const uint64_t *ht, uint64_t h, uint32_t *out_pos, uint8_t *out_st) {
    uint64_t s = (h >> 6) & HT_MASK;
    uint64_t tag = (h >> 33) & 0x7FFFFFFFULL;
    if (tag == 0) tag = 1;
    for (;;) {
        uint64_t v = ht[s];
        if (v == 0) return 0;
        if ((v >> 33) == tag) {
            uint32_t p = (uint32_t)(v & 0xFFFFFFFFULL);
            if (p == MULTI_POS) return 0;
            *out_pos = p; *out_st = (uint8_t)((v >> 32) & 1ULL);
            return 1;
        }
        s = (s + 1) & HT_MASK;
    }
}

typedef struct { gzFile gz; char *buf; size_t pos, len; } FastGz;
static FastGz *fgz_open(const char *path) {
    FastGz *fg = calloc(1, sizeof(FastGz));
    fg->gz = gzopen(path, "rb");
    if (!fg->gz) { perror(path); exit(1); }
    gzbuffer(fg->gz, 1 << 20);
    fg->buf = malloc(1 << 20);
    return fg;
}
static inline int fgz_getc(FastGz *fg) {
    if (fg->pos >= fg->len) {
        int r = gzread(fg->gz, fg->buf, 1 << 20);
        if (r <= 0) return -1;
        fg->len = (size_t)r; fg->pos = 0;
    }
    return (unsigned char)fg->buf[fg->pos++];
}
static void fgz_close(FastGz *fg) { gzclose(fg->gz); free(fg->buf); free(fg); }

static void pass1_index_B(const char *pathB, ContigMap *cm, uint64_t *ht) {
    cm->cap = 1024; cm->nctgs = 0; cm->ctgs = malloc(cm->cap * sizeof(Contig));
    FastGz *fg = fgz_open(pathB);
    uint64_t gpos = 0, nins = 0;
    uint64_t f = 0, r = 0; int valid = 0, c;
    while ((c = fgz_getc(fg)) != -1) {
        if (c == '>') {
            if (cm->nctgs > 0) { cm->ctgs[cm->nctgs-1].len = (uint32_t)(gpos - cm->ctgs[cm->nctgs-1].off); gpos++; }
            if (cm->nctgs == cm->cap) { cm->cap *= 2; cm->ctgs = realloc(cm->ctgs, cm->cap * sizeof(Contig)); }
            char name[128]; int ni = 0, sp = 0;
            while ((c = fgz_getc(fg)) != -1 && c != '\n') {
                if (c == ' ' || c == '\t' || c == '\r') sp = 1;
                else if (!sp && ni < 127) name[ni++] = (char)c;
            }
            name[ni] = 0;
            strcpy(cm->ctgs[cm->nctgs].name, name);
            cm->ctgs[cm->nctgs].off = gpos; cm->ctgs[cm->nctgs].len = 0; cm->nctgs++;
            valid = 0; f = 0; r = 0; continue;
        }
        if (c == '\n' || c == '\r') continue;
        int b = base2i((char)c);
        gpos++;
        if (b >= 4) { valid = 0; f = 0; r = 0; continue; }
        f = ((f << 2) | (uint64_t)b) & KMASK;
        r = (r >> 2) | ((uint64_t)(3 - b) << (2*(K-1)));
        if (++valid >= K) {
            uint64_t canon = (f < r) ? f : r;
            uint64_t h = hash64(canon);
            if ((h & SAMPLE_MASK) == 0) {
                ht_insert(ht, h, (uint32_t)(gpos - K), (f < r) ? 0 : 1);
                nins++;
            }
        }
    }
    if (cm->nctgs > 0) cm->ctgs[cm->nctgs-1].len = (uint32_t)(gpos - cm->ctgs[cm->nctgs-1].off);
    cm->total_len = gpos;
    fgz_close(fg);
    fprintf(stderr, "[Pass1 B] len=%.2f Gb, ctgs=%d, sampled=%llu\n", gpos/1e9, cm->nctgs, (unsigned long long)nins);
    fflush(stderr);
}

typedef struct { uint32_t posA, posB; uint8_t rel_st, good; } Anchor;

typedef struct {
    char chrA[64];
    uint32_t a1, a2;
    uint8_t *seqA_span;
    int32_t ctgB_empty;
    uint32_t bmin_loc, bmax_loc;
    uint8_t rel_st;
    // Filled after Pass 3 refinement:
    uint8_t keep; // 1=RNA, 2=DNA, 0=drop
    uint32_t ins_s, ins_e; // relative to seqA_span
    int16_t tsd_len, polya_len, b_gap;
    uint8_t rev_ins;
    // Filled in Pass 4 source tracing:
    int32_t ctgB_src;
    uint32_t sB0_loc, sB1_loc;
    uint8_t src_st;
    uint16_t src_hits;
    uint8_t *seqB_src;
} Cand;

static int has_N(const uint8_t *s, uint32_t start, uint32_t end) {
    for (uint32_t i = start; i < end; i++) if (s[i] >= 4) return 1;
    return 0;
}

static void pass2_contig_A(const char *cnameA, const uint8_t *seqA, uint32_t lenA,
                           const ContigMap *cm, const uint64_t *ht,
                           Cand **cands_p, size_t *nc_p, size_t *ccap_p) {
    if (lenA < 1000) return;
    size_t cap = 65536, nanc = 0;
    Anchor *anc = malloc(cap * sizeof(Anchor));
    uint64_t f = 0, r = 0; int valid = 0;
    for (uint32_t i = 0; i < lenA; i++) {
        uint8_t b = seqA[i];
        if (b >= 4) { valid = 0; f = 0; r = 0; continue; }
        f = ((f << 2) | b) & KMASK;
        r = (r >> 2) | ((uint64_t)(3 - b) << (2*(K-1)));
        if (++valid >= K) {
            uint64_t canon = (f < r) ? f : r;
            uint64_t h = hash64(canon);
            if ((h & SAMPLE_MASK) == 0) {
                uint32_t posB; uint8_t stB;
                if (ht_lookup(ht, h, &posB, &stB)) {
                    if (nanc == cap) { cap *= 2; anc = realloc(anc, cap * sizeof(Anchor)); }
                    anc[nanc++] = (Anchor){i - K + 1, posB, (uint8_t)(((f < r) ? 0 : 1) ^ stB), 0};
                }
            }
        }
    }
    if (nanc < 10) { free(anc); return; }

    for (size_t i = 0; i < nanc; i++) {
        int supp = 0;
        size_t lo = (i > 6) ? i - 6 : 0;
        size_t hi = (i + 6 < nanc) ? i + 6 : nanc - 1;
        for (size_t j = lo; j <= hi; j++) {
            if (i == j || anc[j].rel_st != anc[i].rel_st) continue;
            int64_t dA = (int64_t)anc[j].posA - (int64_t)anc[i].posA;
            if (dA < -10000 || dA > 10000) continue;
            int64_t dB = (anc[i].rel_st == 0) ? ((int64_t)anc[j].posB - (int64_t)anc[i].posB)
                                              : ((int64_t)anc[i].posB - (int64_t)anc[j].posB);
            int64_t diff = dA - dB;
            if (diff >= -300 && diff <= 300) supp++;
        }
        if (supp >= 2) anc[i].good = 1;
    }
    size_t ng = 0;
    for (size_t i = 0; i < nanc; i++) if (anc[i].good) anc[ng++] = anc[i];

    for (size_t i = 0; i + 1 < ng; i++) {
        if (anc[i].rel_st != anc[i+1].rel_st) continue;
        uint8_t rst = anc[i].rel_st;
        int64_t dA = (int64_t)anc[i+1].posA - (int64_t)anc[i].posA;
        if (dA < 160 || dA > 18000) continue;
        int64_t dB = (rst == 0) ? ((int64_t)anc[i+1].posB - (int64_t)anc[i].posB)
                                : ((int64_t)anc[i].posB - (int64_t)anc[i+1].posB);
        if (dB < -50 || dB > 3500) continue;
        int64_t ins_est = dA - dB;
        if (ins_est < 140 || ins_est > 15000) continue;

        int cB1 = find_ctg(cm, anc[i].posB);
        int cB2 = find_ctg(cm, anc[i+1].posB);
        if (cB1 < 0 || cB1 != cB2) continue;

        uint32_t a1 = anc[i].posA, a2 = anc[i+1].posA + K;
        if (a2 > lenA || has_N(seqA, a1, a2)) continue;
        uint64_t bmin = (anc[i].posB < anc[i+1].posB) ? anc[i].posB : anc[i+1].posB;
        uint64_t bmax = (anc[i].posB > anc[i+1].posB) ? anc[i].posB + K : anc[i+1].posB + K;
        if (bmax > cm->ctgs[cB1].off + cm->ctgs[cB1].len) continue;

        if (*nc_p == *ccap_p) { *ccap_p = *ccap_p ? (*ccap_p * 2) : 8192; *cands_p = realloc(*cands_p, (*ccap_p) * sizeof(Cand)); }
        Cand *cd = &(*cands_p)[(*nc_p)++];
        memset(cd, 0, sizeof(Cand));
        strncpy(cd->chrA, cnameA, 63);
        cd->a1 = a1; cd->a2 = a2;
        cd->seqA_span = malloc(a2 - a1);
        memcpy(cd->seqA_span, seqA + a1, a2 - a1);
        cd->ctgB_empty = cB1;
        cd->bmin_loc = (uint32_t)(bmin - cm->ctgs[cB1].off);
        cd->bmax_loc = (uint32_t)(bmax - cm->ctgs[cB1].off);
        cd->rel_st = rst;
        cd->ctgB_src = -1;
    }
    free(anc);
}

static int detect_polya(const uint8_t *s, uint32_t len) {
    if (len < 30) return 0;
    int bestA = 0, bestT = 0;
    int start3 = (len > 40) ? (int)len - 40 : 0;
    for (int i = start3; i < (int)len; i++) {
        if (s[i] != 0) continue;
        int j = i, mm = 0, run = 0, lastA = i;
        while (j < (int)len) {
            if (s[j] == 0) { run++; lastA = j; }
            else { mm++; if (mm > 1) break; }
            j++;
        }
        if ((int)len - 1 - lastA <= 8 && run > bestA) bestA = run;
    }
    int end5 = (len > 40) ? 40 : (int)len;
    for (int i = 0; i < end5; i++) {
        if (s[i] != 3) continue;
        int j = i, mm = 0, run = 0, firstT = i;
        while (j < (int)len) {
            if (s[j] == 3) { run++; }
            else { mm++; if (mm > 1) break; }
            j++;
        }
        if (firstT <= 8 && run > bestT) bestT = run;
    }
    if (bestA >= 8 && bestT >= 8) return 0;
    if (bestA >= 8) return bestA;
    if (bestT >= 8) return -bestT;
    return 0;
}

// Indel-tolerant 11-mer breakpoint refinement!
static void refine_cand(Cand *cd, const uint8_t *braw, uint32_t blen) {
    uint32_t alen = cd->a2 - cd->a1;
    if (blen < 25 || blen > 4000 || has_N(braw, 0, blen)) return;
    // Build oriented B buffer
    uint8_t bseq[4096];
    if (cd->rel_st == 0) memcpy(bseq, braw, blen);
    else for (uint32_t i = 0; i < blen; i++) bseq[i] = 3 - braw[blen - 1 - i];

    // Map 11-mers of bseq into small array (keep first and last position if unique or small)
    // Even simpler: since blen <= 4000, store 11-mer positions in a tiny hash table of size 8192!
    int16_t bpos[8192]; uint32_t bkey[8192];
    memset(bpos, -1, sizeof(bpos));
    for (uint32_t i = 0; i + 11 <= blen; i++) {
        uint32_t km = 0;
        for (int j = 0; j < 11; j++) km = (km << 2) | bseq[i+j];
        uint32_t h = ((km * 2654435761U) >> 19) & 8191;
        while (bpos[h] != -1) {
            if (bkey[h] == km) { bpos[h] = -2; break; } // multi
            h = (h + 1) & 8191;
        }
        if (bpos[h] == -1) { bkey[h] = km; bpos[h] = (int16_t)i; }
    }

    // Walk from left of A: track rightmost 11-mer matching bseq near left diagonal (|posA - posB| <= 80)
    int best_lA = 11, best_lB = 11;
    uint32_t limL = (blen + 120 < alen) ? (blen + 120) : alen;
    for (uint32_t i = 0; i + 11 <= limL; i++) {
        uint32_t km = 0;
        for (int j = 0; j < 11; j++) km = (km << 2) | cd->seqA_span[i+j];
        uint32_t h = ((km * 2654435761U) >> 19) & 8191;
        while (bpos[h] != -1) {
            if (bkey[h] == km) {
                if (bpos[h] >= 0) {
                    int pb = bpos[h];
                    if (abs((int)i - pb) <= 80 && pb >= best_lB - 20 && (int)i <= best_lA + 150) {
                        best_lA = (int)i + 11;
                        best_lB = pb + 11;
                    }
                }
                break;
            }
            h = (h + 1) & 8191;
        }
    }
    // Extend best_lA/best_lB base-by-base (exact, then allow 1 mismatch if next 4 match)
    while (best_lA < (int)alen && best_lB < (int)blen) {
        if (cd->seqA_span[best_lA] == bseq[best_lB]) { best_lA++; best_lB++; }
        else if (best_lA + 4 < (int)alen && best_lB + 4 < (int)blen &&
                 cd->seqA_span[best_lA+1] == bseq[best_lB+1] && cd->seqA_span[best_lA+2] == bseq[best_lB+2] &&
                 cd->seqA_span[best_lA+3] == bseq[best_lB+3]) { best_lA++; best_lB++; }
        else break;
    }

    // Walk from right of A: track leftmost 11-mer matching bseq near right diagonal (|(alen-i) - (blen-pb)| <= 80)
    int best_rA = (int)alen - 11, best_rB = (int)blen - 11;
    int startR = ((int)alen > (int)blen + 120) ? ((int)alen - (int)blen - 120) : 0;
    for (int i = (int)alen - 11; i >= startR; i--) {
        uint32_t km = 0;
        for (int j = 0; j < 11; j++) km = (km << 2) | cd->seqA_span[i+j];
        uint32_t h = ((km * 2654435761U) >> 19) & 8191;
        while (bpos[h] != -1) {
            if (bkey[h] == km) {
                if (bpos[h] >= 0) {
                    int pb = bpos[h];
                    int dR = ((int)alen - i) - ((int)blen - pb);
                    if (abs(dR) <= 80 && pb <= best_rB + 20 && i >= best_rA - 150) {
                        best_rA = i;
                        best_rB = pb;
                    }
                }
                break;
            }
            h = (h + 1) & 8191;
        }
    }
    while (best_rA > 0 && best_rB > 0) {
        if (cd->seqA_span[best_rA - 1] == bseq[best_rB - 1]) { best_rA--; best_rB--; }
        else if (best_rA >= 4 && best_rB >= 4 &&
                 cd->seqA_span[best_rA-2] == bseq[best_rB-2] && cd->seqA_span[best_rA-3] == bseq[best_rB-3] &&
                 cd->seqA_span[best_rA-4] == bseq[best_rB-4]) { best_rA--; best_rB--; }
        else break;
    }

    if (best_rA - best_lA < 140) return;
    int b_gap = best_rB - best_lB;
    if (b_gap > 20 || b_gap < -45) return;
    int tsd_len = (b_gap < 0) ? (-b_gap) : 0;
    uint32_t ilen = (uint32_t)(best_rA - best_lA);
    int polya = detect_polya(cd->seqA_span + best_lA, ilen);

    if (tsd_len >= 7 && polya != 0) {
        cd->keep = 1; // RNA
        cd->ins_s = (uint32_t)best_lA; cd->ins_e = (uint32_t)best_rA;
        cd->tsd_len = (int16_t)tsd_len;
        cd->polya_len = (int16_t)(polya < 0 ? -polya : polya);
        cd->rev_ins = (polya < 0) ? 1 : 0;
        cd->b_gap = (int16_t)b_gap;
    } else if (tsd_len < 7 && polya == 0 && b_gap >= -6 && b_gap <= 15) {
        cd->keep = 2; // DNA
        cd->ins_s = (uint32_t)best_lA; cd->ins_e = (uint32_t)best_rA;
        cd->tsd_len = (int16_t)tsd_len; cd->polya_len = 0; cd->rev_ins = 0;
        cd->b_gap = (int16_t)b_gap;
    }
}

// Pass 4: Dense 19-mer source-locus index for ONLY kept RNA & DNA insertions!
typedef struct { uint64_t key; int32_t head; uint16_t gcount; } SSlot;
typedef struct { int32_t cand_id; int32_t next; uint8_t st; } SNode;
#define SH_BITS 23
#define SH_SIZE (1 << SH_BITS)
#define SH_MASK (SH_SIZE - 1)

typedef struct { int32_t ctg; uint32_t pos; uint8_t st; } HitB;
static int cmp_hitb(const void *a, const void *b) {
    const HitB *x = (const HitB*)a, *y = (const HitB*)b;
    if (x->ctg != y->ctg) return x->ctg - y->ctg;
    return (x->pos < y->pos) ? -1 : (x->pos > y->pos) ? 1 : 0;
}

static void print_seq(FILE *out, const uint8_t *s, uint32_t start, uint32_t end, int revcomp) {
    if (!revcomp) {
        for (uint32_t i = start; i < end; i++) fputc(I2B[s[i]], out);
    } else {
        for (uint32_t i = end; i > start; i--) {
            uint8_t b = s[i-1];
            fputc(b < 4 ? I2B[3 - b] : 'N', out);
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 4) return 1;
    time_t t0 = time(NULL);

    ContigMap cm;
    uint64_t *ht = calloc(HT_SIZE, sizeof(uint64_t));
    if (!ht) { fprintf(stderr, "OOM ht\n"); return 1; }
    pass1_index_B(argv[2], &cm, ht);
    fprintf(stderr, "[Pass1 done] %.1fs\n", difftime(time(NULL), t0)); fflush(stderr);

    // Pass 2: stream Assembly A
    Cand *cands = NULL; size_t nc = 0, ccap = 0;
    FastGz *fgA = fgz_open(argv[1]);
    size_t acap = 280000000;
    uint8_t *seqA = malloc(acap);
    uint32_t lenA = 0; char cnameA[128] = ""; int c;
    while ((c = fgz_getc(fgA)) != -1) {
        if (c == '>') {
            if (lenA > 0) pass2_contig_A(cnameA, seqA, lenA, &cm, ht, &cands, &nc, &ccap);
            lenA = 0; int ni = 0, sp = 0;
            while ((c = fgz_getc(fgA)) != -1 && c != '\n') {
                if (c == ' ' || c == '\t' || c == '\r') sp = 1;
                else if (!sp && ni < 127) cnameA[ni++] = (char)c;
            }
            cnameA[ni] = 0; continue;
        }
        if (c == '\n' || c == '\r') continue;
        if (lenA + 2 >= acap) { acap = acap * 3 / 2; seqA = realloc(seqA, acap); }
        seqA[lenA++] = (uint8_t)base2i((char)c);
    }
    if (lenA > 0) pass2_contig_A(cnameA, seqA, lenA, &cm, ht, &cands, &nc, &ccap);
    fgz_close(fgA); free(seqA); free(ht);
    fprintf(stderr, "[Pass2 done] %.1fs, raw_empty_site_cands=%zu\n", difftime(time(NULL), t0), nc); fflush(stderr);

    // Pass 3: stream Assembly B to refine empty sites & classify RNA vs DNA!
    int *head_e = malloc(cm.nctgs * sizeof(int));
    int *next_e = malloc((nc + 1) * sizeof(int));
    for (int i = 0; i < cm.nctgs; i++) head_e[i] = -1;
    for (size_t i = 0; i < nc; i++) { next_e[i] = head_e[cands[i].ctgB_empty]; head_e[cands[i].ctgB_empty] = (int)i; }

    FastGz *fgB = fgz_open(argv[2]);
    size_t bcap = 280000000;
    uint8_t *seqB = malloc(bcap);
    uint32_t lenB = 0; int ci = -1;
    while ((c = fgz_getc(fgB)) != -1) {
        if (c == '>') {
            if (ci >= 0 && lenB > 0) {
                for (int idx = head_e[ci]; idx != -1; idx = next_e[idx]) {
                    if (cands[idx].bmax_loc <= lenB)
                        refine_cand(&cands[idx], seqB + cands[idx].bmin_loc, cands[idx].bmax_loc - cands[idx].bmin_loc);
                }
            }
            ci++; lenB = 0;
            while ((c = fgz_getc(fgB)) != -1 && c != '\n') {}
            continue;
        }
        if (c == '\n' || c == '\r') continue;
        if (lenB + 2 >= bcap) { bcap = bcap * 3 / 2; seqB = realloc(seqB, bcap); }
        seqB[lenB++] = (uint8_t)base2i((char)c);
    }
    if (ci >= 0 && lenB > 0) {
        for (int idx = head_e[ci]; idx != -1; idx = next_e[idx]) {
            if (cands[idx].bmax_loc <= lenB)
                refine_cand(&cands[idx], seqB + cands[idx].bmin_loc, cands[idx].bmax_loc - cands[idx].bmin_loc);
        }
    }
    fgz_close(fgB); free(head_e); free(next_e);

    // Compact kept candidates (RNA + DNA), freeing rejected seqA_span
    size_t nk = 0, n_rna_all = 0, n_dna_all = 0;
    for (size_t i = 0; i < nc; i++) {
        if (cands[i].keep) {
            if (cands[i].keep == 1) n_rna_all++; else n_dna_all++;
            cands[nk++] = cands[i];
        } else {
            free(cands[i].seqA_span);
        }
    }
    fprintf(stderr, "[Pass3 done] %.1fs, clean_empty_site: RNA=%zu, DNA=%zu\n", difftime(time(NULL), t0), n_rna_all, n_dna_all); fflush(stderr);

    // Pass 4: Dense 19-mer source tracing! Index every 6th 19-mer of every kept insertion (cap 3M nodes -> ~60 MB)
    SSlot *sht = malloc(SH_SIZE * sizeof(SSlot));
    for (int i = 0; i < SH_SIZE; i++) { sht[i].head = -1; sht[i].gcount = 0; }
    size_t node_cap = 4000000, n_nodes = 0;
    SNode *nodes = malloc(node_cap * sizeof(SNode));

    for (size_t i = 0; i < nk; i++) {
        Cand *cd = &cands[i];
        uint32_t ilen = cd->ins_e - cd->ins_s;
        int step = (ilen > 2000) ? 12 : 5;
        for (uint32_t k = 0; k + SK <= ilen; k += step) {
            uint64_t f = 0, r = 0; int ok = 1;
            for (int j = 0; j < SK; j++) {
                uint8_t b = cd->seqA_span[cd->ins_s + k + j];
                if (b >= 4) { ok = 0; break; }
                f = (f << 2) | b;
                r = (r >> 2) | ((uint64_t)(3 - b) << (2*(SK-1)));
            }
            if (!ok) continue;
            uint64_t canon = (f < r) ? f : r;
            uint8_t st = (f < r) ? 0 : 1;
            uint32_t h = (uint32_t)(hash64(canon) & SH_MASK);
            while (sht[h].head != -1 && sht[h].key != canon) h = (h + 1) & SH_MASK;
            if (sht[h].head == -1) sht[h].key = canon;
            if (sht[h].gcount < 30) { // avoid huge posting lists for identical repeats
                if (n_nodes == node_cap) { node_cap *= 2; nodes = realloc(nodes, node_cap * sizeof(SNode)); }
                nodes[n_nodes] = (SNode){(int32_t)i, sht[h].head, st};
                sht[h].head = (int32_t)n_nodes++;
                sht[h].gcount++;
            } else {
                sht[h].gcount = 9999; // mark high-copy repeat!
            }
        }
    }
    // Reset gcount for non-repeat kmers so Pass 4 counts genome-wide hits in B!
    for (int i = 0; i < SH_SIZE; i++) if (sht[i].head != -1 && sht[i].gcount < 9999) sht[i].gcount = 0;

    // Collect hits per candidate during single stream of Assembly B!
    HitB **cand_hits = calloc(nk, sizeof(HitB*));
    uint32_t *ch_n = calloc(nk, sizeof(uint32_t));
    uint32_t *ch_cap = calloc(nk, sizeof(uint32_t));

    fgB = fgz_open(argv[2]);
    lenB = 0; ci = -1;
    uint64_t bf = 0, br = 0; int bval = 0;
    while ((c = fgz_getc(fgB)) != -1) {
        if (c == '>') {
            ci++; lenB = 0; bf = 0; br = 0; bval = 0;
            while ((c = fgz_getc(fgB)) != -1 && c != '\n') {}
            continue;
        }
        if (c == '\n' || c == '\r') continue;
        int b = base2i((char)c);
        lenB++;
        if (b >= 4) { bval = 0; bf = 0; br = 0; continue; }
        bf = ((bf << 2) | (uint64_t)b) & SKMASK;
        br = (br >> 2) | ((uint64_t)(3 - b) << (2*(SK-1)));
        if (++bval >= SK) {
            uint64_t canon = (bf < br) ? bf : br;
            uint32_t h = (uint32_t)(hash64(canon) & SH_MASK);
            while (sht[h].head != -1) {
                if (sht[h].key == canon) {
                    if (sht[h].gcount < 25) { // ignore high-copy repeats (>25 copies in B!)
                        sht[h].gcount++;
                        uint8_t stB = (bf < br) ? 0 : 1;
                        uint32_t pos = lenB - SK;
                        for (int nd = sht[h].head; nd != -1; nd = nodes[nd].next) {
                            int cid = nodes[nd].cand_id;
                            // Skip hits at the empty site itself!
                            if (ci == cands[cid].ctgB_empty && pos + 3000 >= cands[cid].bmin_loc && pos <= cands[cid].bmax_loc + 3000) continue;
                            if (ch_n[cid] < 2000) {
                                if (ch_n[cid] == ch_cap[cid]) {
                                    ch_cap[cid] = ch_cap[cid] ? ch_cap[cid] * 2 : 16;
                                    cand_hits[cid] = realloc(cand_hits[cid], ch_cap[cid] * sizeof(HitB));
                                }
                                cand_hits[cid][ch_n[cid]++] = (HitB){ci, pos, (uint8_t)(nodes[nd].st ^ stB)};
                            }
                        }
                    }
                    break;
                }
                h = (h + 1) & SH_MASK;
            }
        }
    }
    fgz_close(fgB); free(sht); free(nodes);

    // Find best source cluster per candidate!
    size_t n_traced_rna = 0, n_traced_dna = 0;
    for (size_t i = 0; i < nk; i++) {
        uint32_t nh = ch_n[i];
        if (nh < 4) { free(cand_hits[i]); continue; }
        qsort(cand_hits[i], nh, sizeof(HitB), cmp_hitb);
        uint32_t best_c = 0, bl = 0, br_i = 0, cl = 0;
        for (uint32_t cr = 0; cr < nh; cr++) {
            while (cand_hits[i][cr].ctg != cand_hits[i][cl].ctg || cand_hits[i][cr].pos - cand_hits[i][cl].pos > 15000) cl++;
            uint32_t cnt = cr - cl + 1;
            if (cnt > best_c) { best_c = cnt; bl = cl; br_i = cr; }
        }
        if (best_c >= 4) {
            int sctg = cand_hits[i][bl].ctg;
            int pl = 0, mn = 0;
            for (uint32_t k = bl; k <= br_i; k++) if (cand_hits[i][k].st == 0) pl++; else mn++;
            uint32_t scl = cm.ctgs[sctg].len;
            uint32_t s0 = (cand_hits[i][bl].pos > 1800) ? cand_hits[i][bl].pos - 1800 : 0;
            uint32_t s1 = (cand_hits[i][br_i].pos + SK + 1800 < scl) ? cand_hits[i][br_i].pos + SK + 1800 : scl;
            if (s1 - s0 <= 26000) {
                cands[i].ctgB_src = sctg;
                cands[i].sB0_loc = s0; cands[i].sB1_loc = s1;
                cands[i].src_st = (pl >= mn) ? 0 : 1;
                cands[i].src_hits = (uint16_t)(best_c > 65000 ? 65000 : best_c);
                if (cands[i].keep == 1) n_traced_rna++; else n_traced_dna++;
            }
        }
        free(cand_hits[i]);
    }
    free(cand_hits); free(ch_n); free(ch_cap);
    fprintf(stderr, "[Pass4 trace done] %.1fs, source_traced: RNA=%zu, DNA=%zu\n", difftime(time(NULL), t0), n_traced_rna, n_traced_dna); fflush(stderr);

    // Pass 5: fetch source sequences from B and write final TSV!
    int *head_s = malloc(cm.nctgs * sizeof(int));
    int *next_s = malloc((nk + 1) * sizeof(int));
    for (int i = 0; i < cm.nctgs; i++) head_s[i] = -1;
    for (size_t i = 0; i < nk; i++) {
        if (cands[i].ctgB_src >= 0) { next_s[i] = head_s[cands[i].ctgB_src]; head_s[cands[i].ctgB_src] = (int)i; }
    }
    fgB = fgz_open(argv[2]);
    lenB = 0; ci = -1;
    while ((c = fgz_getc(fgB)) != -1) {
        if (c == '>') {
            if (ci >= 0 && lenB > 0) {
                for (int idx = head_s[ci]; idx != -1; idx = next_s[idx]) {
                    if (cands[idx].sB1_loc <= lenB) {
                        uint32_t sl = cands[idx].sB1_loc - cands[idx].sB0_loc;
                        cands[idx].seqB_src = malloc(sl);
                        memcpy(cands[idx].seqB_src, seqB + cands[idx].sB0_loc, sl);
                    }
                }
            }
            ci++; lenB = 0;
            while ((c = fgz_getc(fgB)) != -1 && c != '\n') {}
            continue;
        }
        if (c == '\n' || c == '\r') continue;
        if (lenB + 2 >= bcap) { bcap = bcap * 3 / 2; seqB = realloc(seqB, bcap); }
        seqB[lenB++] = (uint8_t)base2i((char)c);
    }
    if (ci >= 0 && lenB > 0) {
        for (int idx = head_s[ci]; idx != -1; idx = next_s[idx]) {
            if (cands[idx].sB1_loc <= lenB) {
                uint32_t sl = cands[idx].sB1_loc - cands[idx].sB0_loc;
                cands[idx].seqB_src = malloc(sl);
                memcpy(cands[idx].seqB_src, seqB + cands[idx].sB0_loc, sl);
            }
        }
    }
    fgz_close(fgB); free(seqB); free(head_s); free(next_s);

    FILE *out = fopen(argv[3], "w");
    fprintf(out, "cls\tchrA\tins_s\tins_e\tstrand\tilen\ttsd_len\tpolya_len\tb_gap\tsrc_chrB\tsrc_sB\tsrc_eB\tsrc_hits\tins_seq\tsrc_seq\n");
    for (size_t i = 0; i < nk; i++) {
        Cand *cd = &cands[i];
        if (!cd->seqB_src) continue;
        uint32_t ilen = cd->ins_e - cd->ins_s;
        uint32_t slen = cd->sB1_loc - cd->sB0_loc;
        int rev_src = cd->src_st ^ cd->rev_ins;
        fprintf(out, "%s\t%s\t%llu\t%llu\t%c\t%u\t%d\t%d\t%d\t%s\t%u\t%u\t%u\t",
                cd->keep == 1 ? "RNA" : "DNA", cd->chrA,
                (unsigned long long)(cd->a1 + cd->ins_s), (unsigned long long)(cd->a1 + cd->ins_e),
                cd->rev_ins ? '-' : '+', ilen, cd->tsd_len, cd->polya_len, cd->b_gap,
                cm.ctgs[cd->ctgB_src].name, cd->sB0_loc, cd->sB1_loc, cd->src_hits);
        print_seq(out, cd->seqA_span, cd->ins_s, cd->ins_e, cd->rev_ins);
        fputc('\t', out);
        print_seq(out, cd->seqB_src, 0, slen, rev_src);
        fputc('\n', out);
    }
    fclose(out);
    fprintf(stderr, "[ALL DONE %.1fs]\n", difftime(time(NULL), t0));
    return 0;
}
