#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static uint8_t lut[256];
static uint8_t km_loc[1 << 24];

static void init_lut(void) {
    memset(lut, 4, sizeof(lut));
    lut['A']=lut['a']=0; lut['C']=lut['c']=1; lut['G']=lut['g']=2; lut['T']=lut['t']=3;
}

static uint32_t rc12(uint32_t k) {
    uint32_t r = 0;
    for (int i = 0; i < 12; i++) { r = (r << 2) | (3u - (k & 3u)); k >>= 2; }
    return r;
}

static void check_rec(const char *hdr, const char *seq, size_t len, int min_hits, int min_loci, FILE *out) {
    if (len < 12) return;
    uint32_t k = 0; int run = 0;
    int fh = 0, rh = 0; uint32_t fl = 0, rl = 0;
    for (size_t i = 0; i < len; i++) {
        uint8_t b = lut[(unsigned char)seq[i]];
        if (b > 3) { run = 0; k = 0; continue; }
        k = ((k << 2) | b) & 0xFFFFFFu;
        if (++run >= 12) {
            uint8_t tag = km_loc[k];
            if (tag) {
                if (tag < 128) { fh++; fl |= (1u << (tag - 1)); }
                else           { rh++; rl |= (1u << (tag - 129)); }
            }
        }
    }
    int flc = __builtin_popcount(fl), rlc = __builtin_popcount(rl);
    if ((fh >= min_hits && flc >= min_loci) || (rh >= min_hits && rlc >= min_loci)) {
        fprintf(out, "%s len=%zu fh=%d fl=%d rh=%d rl=%d\n", hdr, len, fh, flc, rh, rlc);
        fwrite(seq, 1, len, out);
        fputc('\n', out);
    }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: fscan_fa loci.txt min_hits min_loci\n"); return 1; }
    init_lut();
    FILE *kf = fopen(argv[1], "r");
    if (!kf) { perror("loci"); return 1; }
    int loc, nkm = 0; char ks[256];
    while (fscanf(kf, "%d %255s", &loc, ks) == 2) {
        size_t sl = strlen(ks);
        for (size_t j = 0; j + 12 <= sl; j++) {
            uint32_t k = 0; int ok = 1;
            for (int i = 0; i < 12; i++) { uint8_t b = lut[(unsigned char)ks[j+i]]; if (b > 3) ok = 0; k = (k << 2) | b; }
            if (ok) { km_loc[k] = (uint8_t)(loc); km_loc[rc12(k)] = (uint8_t)(loc + 128); nkm++; }
        }
    }
    fclose(kf);
    fprintf(stderr, "Loaded %d 12-mers.\n", nkm);
    int min_hits = atoi(argv[2]), min_loci = atoi(argv[3]);

    size_t cap = 1 << 20, len = 0;
    char *seq = malloc(cap);
    char hdr[1024] = "";
    char line[65536];
    size_t nrec = 0;
    while (fgets(line, sizeof(line), stdin)) {
        size_t l = strlen(line);
        while (l && (line[l-1] == '\n' || line[l-1] == '\r')) line[--l] = 0;
        if (line[0] == '>') {
            if (hdr[0]) { check_rec(hdr, seq, len, min_hits, min_loci, stdout); nrec++; }
            snprintf(hdr, sizeof(hdr), "%s", line);
            len = 0;
        } else {
            if (len + l + 1 > cap) {
                while (len + l + 1 > cap) cap *= 2;
                seq = realloc(seq, cap);
            }
            memcpy(seq + len, line, l);
            len += l;
        }
    }
    if (hdr[0]) { check_rec(hdr, seq, len, min_hits, min_loci, stdout); nrec++; }
    fprintf(stderr, "Scanned %zu contigs.\n", nrec);
    free(seq);
    return 0;
}
