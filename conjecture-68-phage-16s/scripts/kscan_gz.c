#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <zlib.h>

// Native zlib multi-member gzip O(1) 12-mer FASTQ scanner with instant fflush!
// Scores DISTINCT hit positions (or total) — better: use 12-mer table with bitmask of distinct probe IDs?
// Even better: 16 MB table storing probe_id (uint16_t, 0 = none; high bit 0x8000 = revcomp)!
// Counting DISTINCT probe hits per read completely eliminates homopolymer/repeat false positives!
static uint16_t tbl_f[1 << 24];
static uint16_t tbl_r[1 << 24];

static inline int b2(unsigned char c) {
    switch(c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}
static uint32_t rc12(uint32_t x) {
    uint32_t r = 0;
    for (int i = 0; i < 12; i++) { r = (r << 2) | (3 - (x & 3)); x >>= 2; }
    return r;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "Usage: kscan_gz probes.txt min_distinct_hits [min_loci]\n"); return 1; }
    int min_hits = atoi(argv[2]);
    int min_loci = argc >= 4 ? atoi(argv[3]) : 1;
    FILE *pf = fopen(argv[1], "r");
    if (!pf) return 2;
    char pbuf[256];
    int locus_id = 0, np = 0;
    // Each line in probes.txt can be "SEQ" or "LOCUS_ID\tSEQ"
    while (fgets(pbuf, sizeof(pbuf), pf)) {
        char *tab = strchr(pbuf, '\t');
        int lid = 0;
        char *s = pbuf;
        if (tab) { *tab = 0; lid = atoi(pbuf); s = tab + 1; }
        else { lid = ++locus_id; }
        size_t L = strcspn(s, "\r\n \t");
        if (L < 12) continue;
        if (lid <= 0 || lid > 65000) lid = 1;
        for (size_t i = 0; i + 12 <= L; i++) {
            uint32_t code = 0; int ok = 1;
            for (int j = 0; j < 12; j++) {
                int v = b2((unsigned char)s[i+j]);
                if (v < 0) { ok = 0; break; }
                code = (code << 2) | (uint32_t)v;
            }
            if (ok) {
                tbl_f[code] = (uint16_t)lid;
                tbl_r[rc12(code)] = (uint16_t)lid;
                np++;
            }
        }
    }
    fclose(pf);
    fprintf(stderr, "Loaded %d 12-mers across loci (min_hits=%d, min_loci=%d)\n", np, min_hits, min_loci);

    gzFile gz = gzdopen(0, "rb");
    if (!gz) { fprintf(stderr, "gzdopen failed\n"); return 3; }
    gzbuffer(gz, 1 << 20);

    static char h[2048], seq[262144], pl[2048], q[262144];
    static uint32_t seen_f[65536], seen_r[65536];
    uint32_t stamp = 0;
    uint64_t nread = 0, nhit = 0;
    const uint32_t mask = (1u << 24) - 1;

    while (gzgets(gz, h, sizeof(h))) {
        if (!gzgets(gz, seq, sizeof(seq))) break;
        if (!gzgets(gz, pl, sizeof(pl))) break;
        if (!gzgets(gz, q, sizeof(q))) break;
        nread++;
        stamp++;
        if (stamp == 0) { memset(seen_f, 0, sizeof(seen_f)); memset(seen_r, 0, sizeof(seen_r)); stamp = 1; }
        uint32_t code = 0; int run = 0, cf = 0, cr = 0, lf = 0, lr = 0;
        for (unsigned char *p = (unsigned char*)seq; *p && *p != '\n' && *p != '\r'; p++) {
            int v = b2(*p);
            if (v < 0) { run = 0; code = 0; continue; }
            code = ((code << 2) | (uint32_t)v) & mask;
            if (++run >= 12) {
                uint16_t df = tbl_f[code];
                if (df) {
                    cf++;
                    if (seen_f[df] != stamp) { seen_f[df] = stamp; lf++; }
                }
                uint16_t dr = tbl_r[code];
                if (dr) {
                    cr++;
                    if (seen_r[dr] != stamp) { seen_r[dr] = stamp; lr++; }
                }
            }
        }
        int best_c = cf >= cr ? cf : cr;
        int best_l = cf >= cr ? lf : lr;
        if (best_c >= min_hits && best_l >= min_loci) {
            nhit++;
            h[strcspn(h, "\r\n")] = 0;
            printf(">%s_h%d_L%d_%c\n%s", h+1, best_c, best_l, cf >= cr ? '+' : '-', seq);
            fflush(stdout);
        }
    }
    int errnum = 0;
    const char *errmsg = gzerror(gz, &errnum);
    gzclose(gz);
    fprintf(stderr, "Scanned %llu reads, hits=%llu (gzerr=%d %s)\n", (unsigned long long)nread, (unsigned long long)nhit, errnum, errmsg ? errmsg : "");
    return 0;
}
