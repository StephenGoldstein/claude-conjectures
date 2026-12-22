#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <zlib.h>

typedef struct {
    char chr[32];
    int pos;
    char strand;
    int next_same; // linked list index for duplicate (chr,pos)
    char site_id[128];
} TargetSite;

typedef struct {
    uint64_t key;
    int head_idx; // index into targets[], -1 if empty
} Slot;

static uint64_t hash_chr_pos(const char *chr, int pos) {
    uint64_t h = 1469598103934665603ULL;
    for (const unsigned char *p = (const unsigned char *)chr; *p; p++) {
        h ^= *p;
        h *= 1099511628211ULL;
    }
    h ^= (uint64_t)pos * 0x9e3779b97f4a7c15ULL;
    h ^= h >> 30; h *= 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27; h *= 0x94d049bb133111ebULL;
    h ^= h >> 31;
    return h ? h : 1;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s <sites.tsv> <TABLE1_hg38_v3.txt.gz> <out.tsv>\n", argv[0]);
        return 1;
    }
    FILE *fs = fopen(argv[1], "r");
    if (!fs) { perror("fopen sites"); return 1; }
    int cap = 65536, n = 0;
    TargetSite *sites = malloc(sizeof(TargetSite) * cap);
    char line[4096];
    // skip header
    if (!fgets(line, sizeof(line), fs)) return 1;
    while (fgets(line, sizeof(line), fs)) {
        if (n >= cap) { cap *= 2; sites = realloc(sites, sizeof(TargetSite) * cap); }
        char *p1 = strtok(line, "\t\r\n");
        char *p2 = strtok(NULL, "\t\r\n");
        char *p3 = strtok(NULL, "\t\r\n");
        char *p4 = strtok(NULL, "\t\r\n");
        if (!p1 || !p2 || !p3 || !p4) continue;
        strncpy(sites[n].site_id, p1, 127); sites[n].site_id[127] = 0;
        strncpy(sites[n].chr, p2, 31); sites[n].chr[31] = 0;
        sites[n].pos = atoi(p3);
        sites[n].strand = p4[0];
        sites[n].next_same = -1;
        n++;
    }
    fclose(fs);

    size_t hsz = 1;
    while (hsz < (size_t)n * 4) hsz <<= 1;
    if (hsz < 1024) hsz = 1024;
    size_t mask = hsz - 1;
    Slot *ht = malloc(sizeof(Slot) * hsz);
    for (size_t i = 0; i < hsz; i++) { ht[i].key = 0; ht[i].head_idx = -1; }

    for (int i = 0; i < n; i++) {
        uint64_t k = hash_chr_pos(sites[i].chr, sites[i].pos);
        size_t idx = (size_t)k & mask;
        while (ht[idx].key != 0) {
            if (ht[idx].key == k) {
                int h = ht[idx].head_idx;
                if (sites[h].pos == sites[i].pos && strcmp(sites[h].chr, sites[i].chr) == 0) {
                    sites[i].next_same = h;
                    ht[idx].head_idx = i;
                    goto inserted;
                }
            }
            idx = (idx + 1) & mask;
        }
        ht[idx].key = k;
        ht[idx].head_idx = i;
        inserted:;
    }
    fprintf(stderr, "Loaded %d target sites into hash table (%zu slots)\n", n, hsz);

    gzFile gz = gzopen(argv[2], "rb");
    if (!gz) { perror("gzopen"); return 1; }
    gzbuffer(gz, 1 << 20);
    FILE *fo = fopen(argv[3], "w");
    if (!fo) { perror("fopen out"); return 1; }
    fprintf(fo, "site_id\tchr\tpos1\tstrand\tredi_ref\tredi_ed\tredi_type\tredi_repeat\tnSamples\tnTissues\tnBodySites\tmean_nz_body\tmax_body\tmean_all56\tredinet_mean\n");

    char *buf = malloc(1 << 20);
    // skip header
    if (!gzgets(gz, buf, 1 << 20)) return 1;
    long scanned = 0, matched = 0;
    while (gzgets(gz, buf, 1 << 20)) {
        scanned++;
        // fast scan to col 1 (Region) and col 2 (Position)
        char *c0 = buf;
        char *c1 = strchr(c0, '\t'); if (!c1) continue; c1++;
        char *c2 = strchr(c1, '\t'); if (!c2) continue; *c2 = 0; c2++;
        char *c3 = strchr(c2, '\t'); if (!c3) continue; *c3 = 0; c3++;
        int pos = atoi(c2);
        uint64_t k = hash_chr_pos(c1, pos);
        size_t idx = (size_t)k & mask;
        int head = -1;
        while (ht[idx].key != 0) {
            if (ht[idx].key == k) {
                int h = ht[idx].head_idx;
                if (sites[h].pos == pos && strcmp(sites[h].chr, c1) == 0) {
                    head = h;
                    break;
                }
            }
            idx = (idx + 1) & mask;
        }
        if (head < 0) continue;

        // Parse remaining needed columns:
        // c3 is col 3 (Ref). Let's split columns 3..42
        char *cols[45];
        cols[1] = c1; cols[2] = c2; cols[3] = c3;
        int ci = 3;
        char *p = c3;
        while (ci < 43) {
            char *t = strchr(p, '\t');
            if (!t) break;
            *t = 0;
            p = t + 1;
            cols[++ci] = p;
        }
        if (ci < 28) continue;
        // strip newline on last col
        char *nl = strchr(cols[ci], '\n'); if (nl) *nl = 0;
        char *cr = strchr(cols[ci], '\r'); if (cr) *cr = 0;

        char rstrand = cols[5][0];
        // Parse PlotsBody (col 28): 56 hyphen-separated groups of 6 comma-sep floats (index 3 = mean)
        double sum_mean = 0.0, max_mean = 0.0;
        int n_nz = 0;
        char *pb = cols[28];
        char *g = pb;
        while (g && *g) {
            char *dash = strchr(g, '-');
            if (dash) *dash = 0;
            // parse 4th comma-separated float (mean)
            char *q = g;
            for (int f = 0; f < 3 && q; f++) {
                q = strchr(q, ',');
                if (q) q++;
            }
            if (q) {
                double m = atof(q);
                if (m > 0.0) {
                    sum_mean += m;
                    if (m > max_mean) max_mean = m;
                    n_nz++;
                }
            }
            g = dash ? dash + 1 : NULL;
        }
        double mean_nz = n_nz > 0 ? (sum_mean / n_nz) : 0.0;
        double mean_all56 = sum_mean / 56.0;
        const char *redinet = (ci >= 42) ? cols[42] : "-1";

        for (int s = head; s >= 0; s = sites[s].next_same) {
            if (sites[s].strand == rstrand || sites[s].strand == '.') {
                fprintf(fo, "%s\t%s\t%d\t%c\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.5f\t%.5f\t%.5f\t%s\n",
                        sites[s].site_id, sites[s].chr, sites[s].pos, rstrand,
                        cols[3], cols[4], cols[7], cols[9],
                        cols[23], cols[24], cols[27],
                        mean_nz, max_mean, mean_all56, redinet);
                matched++;
            }
        }
    }
    gzclose(gz);
    fclose(fo);
    free(buf); free(ht); free(sites);
    fprintf(stderr, "Scanned %ld REDIportal rows, matched %ld target sites\n", scanned, matched);
    return 0;
}
