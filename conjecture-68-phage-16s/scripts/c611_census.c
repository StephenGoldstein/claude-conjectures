#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void rc_str(const char *s, char *d, size_t n) {
    static const char c[256] = {['A']='T',['T']='A',['C']='G',['G']='C',['a']='T',['t']='A',['c']='G',['g']='C'};
    for (size_t i = 0; i < n; i++) { char ch = c[(unsigned char)s[n-1-i]]; d[i] = ch ? ch : 'N'; }
    d[n] = 0;
}

static void check_one(const char *hdr, const char *s, char st) {
    // Check 1: AAAGTCG followed by 0 or 1 base + AACAAGGTAGG (phage G1509!)
    const char *p = strstr(s, "AAAGTCG");
    while (p) {
        if ((p[7] != '\0' && strncmp(p + 8, "AACAAGGTAGG", 11) == 0) ||
            strncmp(p + 7, "AACAAGGTAGG", 11) == 0) {
            char u = (strncmp(p + 7, "AACAAGGTAGG", 11) == 0) ? '-' : p[7];
            printf("PH_G1509\tU=%c\t%c\t%s\t%s\n", u, st, hdr, s);
            return;
        }
        p = strstr(p + 1, "AAAGTCG");
    }
    // Check 2: GATGACTGGGGTAAAGTCG or AGTGACTGGGGTAAAGTCG or GGCGACTGGGGTAAAGTCG -> ANY U1498 + ANY h45!
    const char *ancs[3] = {"GATGACTGGGGTAAAGTCG", "AGTGACTGGGGTAAAGTCG", "GGCGACTGGGGTAAAGTCG"};
    for (int i = 0; i < 3; i++) {
        const char *q = strstr(s, ancs[i]);
        if (q) {
            char u = q[19] ? q[19] : '?';
            printf("CLADE_%d\tU=%c\t%c\t%s\t%s\n", i, u, st, hdr, s);
            return;
        }
    }
    // Check 3: ANY phage h45 motif (TAGGGGTAGCG, TAGGGGTACCG, GGAAGCTGTCCCTGG, GGAAGGTGCCCCTGG, GGAAGGTGTCCCTGG)
    const char *h45s[5] = {"TAGGGGTAGCG", "TAGGGGTACCG", "GGAAGCTGTCCCTGG", "GGAAGGTGCCCCTGG", "GGAAGGTGTCCCTGG"};
    for (int i = 0; i < 5; i++) {
        if (strstr(s, h45s[i]) && !strstr(s, "AAATAACTCC")) {
            printf("H45_%d\tU=?\t%c\t%s\t%s\n", i, st, hdr, s);
            return;
        }
    }
}

int main(void) {
    size_t cap = 1 << 20, len = 0;
    char *seq = malloc(cap), *rc = malloc(cap), hdr[1024] = "", line[65536];
    while (fgets(line, sizeof(line), stdin)) {
        size_t l = strlen(line);
        while (l && (line[l-1] == '\n' || line[l-1] == '\r')) line[--l] = 0;
        if (line[0] == '>') {
            if (hdr[0] && len >= 30 && len <= 5000) {
                check_one(hdr, seq, '+');
                rc_str(seq, rc, len);
                check_one(hdr, rc, '-');
            }
            snprintf(hdr, sizeof(hdr), "%s", line);
            len = 0;
        } else {
            if (len + l + 2 > cap) { while (len + l + 2 > cap) cap *= 2; seq = realloc(seq, cap); rc = realloc(rc, cap); }
            memcpy(seq + len, line, l);
            len += l; seq[len] = 0;
        }
    }
    if (hdr[0] && len >= 30 && len <= 5000) { check_one(hdr, seq, '+'); rc_str(seq, rc, len); check_one(hdr, rc, '-'); }
    return 0;
}
