#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <zlib.h>

/* Fast 6-frame stop-to-stop ORF extractor (min_aa = 45) for genomic HMM ADAR verification */
static const char CODON[64] = {
    'K','N','K','N','T','T','T','T','R','S','R','S','I','I','M','I',
    'Q','H','Q','H','P','P','P','P','R','R','R','R','L','L','L','L',
    'E','D','E','D','A','A','A','A','G','G','G','G','V','V','V','V',
    '*','Y','*','Y','S','S','S','S','*','C','W','C','L','F','L','F'
};
/* A=0, C=1, G=2, T=3 -> codon index: (b0<<4)|(b1<<2)|b2 */
static inline int enc(char c) {
    if (c=='A'||c=='a') return 0;
    if (c=='C'||c=='c') return 1;
    if (c=='G'||c=='g') return 2;
    if (c=='T'||c=='t') return 3;
    return -1;
}

static void emit_orfs(const char *cname, const uint8_t *seq, uint32_t len, int min_aa, FILE *out) {
    char *aa = malloc(len / 3 + 16);
    for (int strand = 0; strand < 2; strand++) {
        for (int frame = 0; frame < 3; frame++) {
            int olen = 0;
            uint32_t ostart = 0;
            for (uint32_t pos = frame; pos + 3 <= len; pos += 3) {
                int b0, b1, b2;
                if (strand == 0) {
                    b0 = seq[pos]; b1 = seq[pos+1]; b2 = seq[pos+2];
                } else {
                    uint32_t r = len - 1 - pos;
                    b0 = (seq[r] < 4) ? (3 - seq[r]) : 4;
                    b1 = (seq[r-1] < 4) ? (3 - seq[r-1]) : 4;
                    b2 = (seq[r-2] < 4) ? (3 - seq[r-2]) : 4;
                }
                char c = (b0 < 4 && b1 < 4 && b2 < 4) ? CODON[(b0 << 4) | (b1 << 2) | b2] : '*';
                if (c == '*') {
                    if (olen >= min_aa) {
                        aa[olen] = '\0';
                        uint32_t gstart = (strand == 0) ? ostart : (len - pos);
                        uint32_t gend   = (strand == 0) ? pos : (len - ostart);
                        fprintf(out, ">%s|%c|%u|%u\n%s\n", cname, strand ? '-' : '+', gstart, gend, aa);
                    }
                    olen = 0;
                } else {
                    if (olen == 0) ostart = pos;
                    aa[olen++] = c;
                }
            }
            if (olen >= min_aa) {
                aa[olen] = '\0';
                uint32_t gstart = (strand == 0) ? ostart : 0;
                uint32_t gend   = (strand == 0) ? len : (len - ostart);
                fprintf(out, ">%s|%c|%u|%u\n%s\n", cname, strand ? '-' : '+', gstart, gend, aa);
            }
        }
    }
    free(aa);
}

int main(int argc, char **argv) {
    if (argc < 3) return 1;
    int min_aa = (argc >= 4) ? atoi(argv[3]) : 45;
    gzFile fp = gzopen(argv[1], "rb");
    if (!fp) return 1;
    FILE *out = fopen(argv[2], "w");
    char buf[65536], cname[256] = "";
    uint8_t *seq = NULL;
    uint32_t len = 0, cap = 0;
    while (gzgets(fp, buf, sizeof(buf))) {
        if (buf[0] == '>') {
            if (seq && len >= 300) emit_orfs(cname, seq, len, min_aa, out);
            char *p = buf + 1; int i = 0;
            while (*p && *p != ' ' && *p != '\t' && *p != '\n' && *p != '\r' && i < 250) cname[i++] = *p++;
            cname[i] = '\0';
            len = 0;
        } else {
            for (char *p = buf; *p; p++) {
                if (*p <= ' ') continue;
                if (len == cap) { cap = cap ? cap * 2 : 65536; seq = realloc(seq, cap); }
                int e = enc(*p);
                seq[len++] = (e >= 0) ? (uint8_t)e : 4;
            }
        }
    }
    if (seq && len >= 300) emit_orfs(cname, seq, len, min_aa, out);
    free(seq);
    fclose(out);
    gzclose(fp);
    return 0;
}
