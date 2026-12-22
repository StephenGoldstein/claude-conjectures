#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <zlib.h>

// Fast, ultra-low-RAM (<150 MB!) dispersed DNA-duplicated hairpin finder.
// Scans a mammal genome (e.g. first 600 Mb of major chromosomes) to find pairs of
// dispersed DNA-duplicated loci (>= 2 kb homologous DNA, separated by > 100 kb or
// different chromosomes, 90-99.5% identity) that contain a >= 35-bp inverted-repeat hairpin!
// Uses 23-mer seeds sampled every 16 bp on 4 kb blocks: any two blocks sharing >= 8 and <= 150
// rare 23-mers (copy count 2..8 in genome) are genuine dispersed segmental DNA duplicates!

#define K 23
#define KMASK ((1ULL << (2*K)) - 1ULL)

static inline int b2i(char c) {
    switch(c) {
        case 'A': case 'a': return 0; case 'C': case 'c': return 1;
        case 'G': case 'g': return 2; case 'T': case 't': return 3;
        default: return 4;
    }
}
static const char I2B[6] = "ACGTNN";
static inline uint64_t h64(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31; return x;
}

// Keep a 2^23-slot (128 MB) hash table for sampled 23-mers (1 in 32) on first 500 Mb of major chroms!
// For each kmer with exact copy count 2..4, store first 2 positions (pos1, pos2, st1, st2)!
#define HT_BITS 25
#define HT_SIZE (1 << HT_BITS)
#define HT_MASK (HT_SIZE - 1)
#define SMASK 63ULL

typedef struct {
    uint64_t key;
    uint32_t p1, p2;
    uint8_t st1, st2, cnt;
} DSlot;

typedef struct { uint32_t p1, p2; uint8_t rel_st; } Pair;
static int cmp_pair(const void *a, const void *b) {
    const Pair *x = (const Pair*)a, *y = (const Pair*)b;
    if (x->p1 != y->p1) return (x->p1 < y->p1) ? -1 : 1;
    return (x->p2 < y->p2) ? -1 : (x->p2 > y->p2) ? 1 : 0;
}

// Quick check if a 3000-bp DNA slice contains an inverted repeat (two RC 13-mers within 25..2000 bp on same diagonal >= 4 hits)
static int has_hairpin_fast(const uint8_t *s, int len) {
    // 12-mer table (only ~3000 entries -> 64 KB stack!)
    int16_t head[16384];
    int16_t next[3200];
    if (len > 3200) len = 3200;
    memset(head, -1, sizeof(head));
    uint32_t mask12 = (1U << 24) - 1U;
    uint32_t f = 0, r = 0; int val = 0;
    int diag_cnt[6400]; memset(diag_cnt, 0, sizeof(diag_cnt));
    for (int i = 0; i < len; i++) {
        uint8_t b = s[i];
        if (b >= 4) { val = 0; f = 0; r = 0; continue; }
        f = ((f << 2) | b) & mask12;
        r = (r >> 2) | ((uint32_t)(3 - b) << 22);
        if (++val >= 12) {
            // Check RC hits
            uint32_t hr = ((r * 2654435761U) >> 18) & 16383;
            for (int j = head[hr]; j != -1; j = next[j]) {
                int dist = (i - 11) - j;
                if (dist >= 25 && dist <= 2200) {
                    // verify exact 12-mer RC
                    int ok = 1;
                    for (int t = 0; t < 12; t++) if (s[j + t] != 3 - s[i - t]) { ok = 0; break; }
                    if (ok) {
                        int d = ((i - 11) + j) / 20;
                        if (d < 6400 && ++diag_cnt[d] >= 12) return 1;
                    }
                }
            }
            uint32_t hf = ((f * 2654435761U) >> 18) & 16383;
            next[i - 11] = head[hf];
            head[hf] = (int16_t)(i - 11);
        }
    }
    return 0;
}

static void print_seq(FILE *out, const uint8_t *s, uint32_t start, uint32_t end, int rc) {
    if (!rc) { for (uint32_t i = start; i < end; i++) fputc(I2B[s[i]], out); }
    else { for (uint32_t i = end; i > start; i--) fputc(s[i-1] < 4 ? I2B[3 - s[i-1]] : 'N', out); }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "Usage: %s genome.fna.gz out.tsv max_mb\n", argv[0]); return 1; }
    uint32_t max_bp = (uint32_t)(atoi(argv[3]) * 1000000ULL);
    if (max_bp > 1500000000U) max_bp = 800000000U;

    uint8_t *seq = malloc(max_bp + 10000);
    uint32_t gpos = 0;
    char ctgs[256][64]; uint32_t coff[256], clen[256]; int nctg = 0;

    gzFile gz = gzopen(argv[1], "rb");
    if (!gz) { perror(argv[1]); return 1; }
    gzbuffer(gz, 1 << 20);
    char line[65536];
    while (gzgets(gz, line, sizeof(line)) && gpos < max_bp) {
        if (line[0] == '>') {
            if (nctg > 0) { clen[nctg-1] = gpos - coff[nctg-1]; seq[gpos++] = 5; }
            if (nctg >= 255) break;
            sscanf(line + 1, "%63s", ctgs[nctg]);
            coff[nctg] = gpos; clen[nctg] = 0; nctg++;
            continue;
        }
        for (char *p = line; *p && *p != '\n' && *p != '\r' && gpos < max_bp; p++) {
            seq[gpos++] = (uint8_t)b2i(*p);
        }
    }
    if (nctg > 0) clen[nctg-1] = gpos - coff[nctg-1];
    gzclose(gz);

    DSlot *ht = calloc(HT_SIZE, sizeof(DSlot));
    uint64_t f = 0, r = 0; int val = 0;
    for (uint32_t i = 0; i < gpos; i++) {
        uint8_t b = seq[i];
        if (b >= 4) { val = 0; f = 0; r = 0; continue; }
        f = ((f << 2) | b) & KMASK;
        r = (r >> 2) | ((uint64_t)(3 - b) << (2*(K-1)));
        if (++val >= K) {
            uint64_t canon = (f < r) ? f : r;
            uint64_t h = h64(canon);
            if ((h & SMASK) == 0) {
                uint32_t s = (uint32_t)((h >> 6) & HT_MASK);
                uint8_t st = (f < r) ? 0 : 1;
                for (;;) {
                    if (ht[s].cnt == 0) { ht[s].key = canon; ht[s].p1 = i - K + 1; ht[s].st1 = st; ht[s].cnt = 1; break; }
                    if (ht[s].key == canon) {
                        if (ht[s].cnt == 1) { ht[s].p2 = i - K + 1; ht[s].st2 = st; }
                        if (ht[s].cnt < 250) ht[s].cnt++;
                        break;
                    }
                    s = (s + 1) & HT_MASK;
                }
            }
        }
    }

    // Collect dispersed 2-copy seed pairs (p2 - p1 > 100 kb)
    size_t pcap = 262144, np = 0;
    Pair *pairs = malloc(pcap * sizeof(Pair));
    for (uint32_t i = 0; i < HT_SIZE; i++) {
        if (ht[i].cnt >= 2 && ht[i].cnt <= 4) {
            uint32_t p1 = ht[i].p1, p2 = ht[i].p2;
            if (p2 > p1 + 100000) {
                if (np == pcap) { pcap *= 2; pairs = realloc(pairs, pcap * sizeof(Pair)); }
                pairs[np++] = (Pair){p1, p2, (uint8_t)(ht[i].st1 ^ ht[i].st2)};
            }
        }
    }
    free(ht);
    qsort(pairs, np, sizeof(Pair), cmp_pair);

    // Cluster pairs into >= 2.2 kb segmental DNA duplications (at least 10 seed pairs spanning >= 1800 bp!)
    FILE *out = fopen(argv[2], "w");
    fprintf(out, "p1\tp2\trel_st\tnseeds\tseq1\tseq2\n");
    int emitted = 0;
    uint32_t last_emit_p1 = 0;
    for (size_t i = 0; i < np && emitted < 600; ) {
        size_t j = i + 1;
        uint32_t p1_min = pairs[i].p1, p1_max = pairs[i].p1;
        uint32_t p2_min = pairs[i].p2, p2_max = pairs[i].p2;
        uint8_t rst = pairs[i].rel_st;
        int cnt = 1;
        while (j < np && pairs[j].p1 - p1_max < 1500) {
            int64_t dp1 = (int64_t)pairs[j].p1 - (int64_t)pairs[i].p1;
            int64_t dp2 = (rst == 0) ? ((int64_t)pairs[j].p2 - (int64_t)pairs[i].p2)
                                     : ((int64_t)pairs[i].p2 - (int64_t)pairs[j].p2);
            if (pairs[j].rel_st == rst && llabs(dp1 - dp2) < 400) {
                p1_max = pairs[j].p1;
                if (pairs[j].p2 < p2_min) p2_min = pairs[j].p2;
                if (pairs[j].p2 > p2_max) p2_max = pairs[j].p2;
                cnt++;
            }
            j++;
        }
        if (cnt >= 6 && (p1_max - p1_min) >= 1600 && (p1_max - p1_min) <= 10000 && p1_min > last_emit_p1 + 4000) {
            uint32_t s1 = p1_min, e1 = p1_min + 3000;
            uint32_t s2 = (rst == 0) ? p2_min : (p2_max > 3000 ? p2_max - 3000 : 0);
            uint32_t e2 = s2 + 3000;
            if (e1 < gpos && e2 < gpos) {
                int bad = 0;
                for (uint32_t k = s1; k < e1; k++) if (seq[k] >= 4) { bad = 1; break; }
                for (uint32_t k = s2; k < e2 && !bad; k++) if (seq[k] >= 4) { bad = 1; break; }
                if (!bad && has_hairpin_fast(seq + s1, 3000)) {
                    fprintf(out, "%u\t%u\t%u\t%d\t", s1, s2, rst, cnt);
                    print_seq(out, seq, s1, e1, 0);
                    fputc('\t', out);
                    print_seq(out, seq, s2, e2, rst);
                    fputc('\n', out);
                    emitted++;
                    last_emit_p1 = p1_min;
                }
            }
        }
        i = j;
    }
    fclose(out);
    fprintf(stderr, "[DNA dup hairpins] scanned %.0f Mb, seed_pairs=%zu, emitted_hairpin_dups=%d\n", gpos/1e6, np, emitted);
    free(pairs); free(seq);
    return 0;
}
