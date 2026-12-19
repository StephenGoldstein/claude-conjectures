#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void rc_str(const char *s, char *d, size_t n) {
    static const char c[256] = {['A']='T',['T']='A',['C']='G',['G']='C',['a']='T',['t']='A',['c']='G',['g']='C'};
    for (size_t i = 0; i < n; i++) { char ch = c[(unsigned char)s[n-1-i]]; d[i] = ch ? ch : 'N'; }
    d[n] = 0;
}

static const char *PROBES[] = {
    "AACAAGGTAGGGGTA",   // phage h45 immediately past U1498!
    "AAGTCGTAACAAGGTAGGG",
    "AAGTCGAAACAAGGTAGGG",
    "AAGTCGCAACAAGGTAGGG",
    "AAGTCGGAACAAGGTAGGG",
    "AAGTCGAACAAGGTAGGG", // 1-bp deletion at U1498!
    "TAGGGGTACCGGAAG",
    "GGAAGGTGCCCCTGG",
    "GGAAGGTGTCCCTGG",
    "CCATGGAAGTTGTTA",
    "CCATGGAAGTTGTCG",
    "GGCGTTCACCACAGT",
    "GAAGTTCACCACAGT",
    "GCGCCGACCACAGTA",
    "GGTGGCAGTGACTGGG",
    "GTAGCGGCGACTGGGG",
    "GTAGCGATGACTGGGG",
    "TAGTGAGCGATGACTG",  // Raritan cellular operon 1470-1485!
    "AGCGGAAGCTGCGGCT",  // Raritan cellular operon h45!
    NULL
};

static char *RPROBES[32];

static void check(const char *run, const char *hdr, const char *seq, size_t len) {
    if (len < 30 || len > 5000) return;
    static char *rc = NULL; static size_t rcap = 0;
    if (len + 4 > rcap) { rcap = (len + 4) * 2; rc = realloc(rc, rcap); }
    for (int i = 0; PROBES[i]; i++) {
        if (strstr(seq, PROBES[i])) {
            // Skip plain cellular operon h45 unless accompanied by clade upstream or U1498
            if (i == 18 && !strstr(seq, "TGGGGTAAAG")) continue;
            printf("%s\t+\t%s\t%s\t%s\n", run, PROBES[i], hdr, seq);
            return;
        }
        if (strstr(seq, RPROBES[i])) {
            rc_str(seq, rc, len);
            if (i == 18 && !strstr(rc, "TGGGGTAAAG")) continue;
            printf("%s\t-\t%s\t%s\t%s\n", run, PROBES[i], hdr, rc);
            return;
        }
    }
}

int main(int argc, char **argv) {
    const char *run = argc > 1 ? argv[1] : "RUN";
    for (int i = 0; PROBES[i]; i++) {
        size_t n = strlen(PROBES[i]);
        RPROBES[i] = malloc(n + 1);
        rc_str(PROBES[i], RPROBES[i], n);
    }
    size_t cap = 1 << 20, len = 0;
    char *seq = malloc(cap), hdr[1024] = "", line[65536];
    while (fgets(line, sizeof(line), stdin)) {
        size_t l = strlen(line);
        while (l && (line[l-1] == '\n' || line[l-1] == '\r')) line[--l] = 0;
        if (line[0] == '>') {
            if (hdr[0]) check(run, hdr, seq, len);
            snprintf(hdr, sizeof(hdr), "%s", line);
            len = 0;
        } else {
            if (len + l + 1 > cap) { while (len + l + 1 > cap) cap *= 2; seq = realloc(seq, cap); }
            memcpy(seq + len, line, l);
            len += l; seq[len] = 0;
        }
    }
    if (hdr[0]) check(run, hdr, seq, len);
    return 0;
}
