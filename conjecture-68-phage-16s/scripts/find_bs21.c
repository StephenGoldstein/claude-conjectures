#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static uint8_t lut[256];
static const char CTAB[65] = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";

static void init_lut(void) {
    memset(lut, 4, sizeof(lut));
    lut['A']=lut['a']=0; lut['C']=lut['c']=1; lut['G']=lut['g']=2; lut['T']=lut['t']=3;
}

// Reference phage LR796341 bS21 (74 aa):
// VKPIYGNSVIVKDGKVEQALRKFKKKVMESGLLQELRDREFYEKPTTARKKKKAAAKNRHRKELAKQALPKKLY
// Also check general bacterial bS21 consensus:
// M..IKVRENEPFDVALRRFKRSCEKAGVLAEVRRREFYEKPTTERKRAKASAVKRHAKKLARENARRTRLY
// Notice universal bS21 core around positions 28-52:
//   ...L..[EV]..R[ED]FY.KP[TS]...[RK][RK]...  OR  ...ALR.FK...  OR  ...FY.KPT...  OR  ...R[DE]F[YF]..P...
// Even better: score every 20-aa window against BOTH LR796341 bS21 (pos 15..55) AND E.coli bS21!

static const char *REF1 = "VKPIYGNSVIVKDGKVEQALRKFKKKVMESGLLQELRDREFYEKPTTARKKKKAAAKNRHRKELAKQALPKKLY";
static const char *REF2 = "MPVIKVRENEPFDVALRRFKRSCEKAGVLAEVRRREFYEKPTTERKRAKASAVKRHAKKLARENARRTRLY";

static int best_match(const char *aa, int n, int *best_pos, int *which) {
    // Slide REF1[10..55] (45 aa) and REF2[10..55] across aa
    int best = 0;
    const char *refs[2] = {REF1, REF2};
    int rlens[2] = {74, 71};
    for (int r = 0; r < 2; r++) {
        // quick anchor: require at least 1 of these conserved 2-mers or singletons in window?
        // Actually fast exact-match score over the 45-aa core [12..57]
        const char *core = refs[r] + 12;
        int clen = 45;
        for (int i = 0; i <= n - clen; i++) {
            int sc = 0;
            for (int j = 0; j < clen; j++) if (aa[i+j] == core[j]) sc++;
            if (sc > best) { best = sc; *best_pos = i; *which = r; }
        }
    }
    return best;
}

static void scan_seq(const char *hdr, const char *seq, size_t len, int min_sc) {
    if (len < 160) return;
    static char *rc = NULL, *aa = NULL;
    static size_t rcap = 0;
    if (len + 16 > rcap) {
        rcap = (len + 16) * 2;
        rc = realloc(rc, rcap);
        aa = realloc(aa, rcap);
    }
    static const char comp[256] = { ['A']='T',['T']='A',['C']='G',['G']='C',['a']='T',['t']='A',['c']='G',['g']='C' };
    for (size_t i = 0; i < len; i++) {
        char c = comp[(unsigned char)seq[len - 1 - i]];
        rc[i] = c ? c : 'N';
    }
    const char *strands[2] = {seq, rc};
    for (int st = 0; st < 2; st++) {
        const char *s = strands[st];
        for (int fr = 0; fr < 3; fr++) {
            int n = 0;
            for (size_t i = fr; i + 2 < len; i += 3) {
                uint8_t b0 = lut[(unsigned char)s[i]], b1 = lut[(unsigned char)s[i+1]], b2 = lut[(unsigned char)s[i+2]];
                aa[n++] = (b0 < 4 && b1 < 4 && b2 < 4) ? CTAB[(b0<<4)|(b1<<2)|b2] : 'X';
            }
            aa[n] = 0;
            int bp = 0, wh = 0;
            int sc = best_match(aa, n, &bp, &wh);
            if (sc >= min_sc) {
                int s0 = bp > 20 ? bp - 20 : 0;
                int e0 = bp + 65 < n ? bp + 65 : n;
                printf("%s len=%zu st=%c fr=%d sc=%d/45 ref=%s aa=", hdr, len, st?'-':'+', fr, sc, wh?"EC":"PH");
                fwrite(aa + s0, 1, e0 - s0, stdout);
                putchar('\n');
                // Also print full contig if sc >= 20 (strong phage-like!)
                if (sc >= 20 && wh == 0) {
                    printf("DNA: ");
                    fwrite(s, 1, len, stdout);
                    putchar('\n');
                }
            }
        }
    }
}

int main(int argc, char **argv) {
    init_lut();
    int min_sc = argc > 1 ? atoi(argv[1]) : 16;
    size_t cap = 1 << 20, len = 0;
    char *seq = malloc(cap);
    char hdr[1024] = "", line[65536];
    while (fgets(line, sizeof(line), stdin)) {
        size_t l = strlen(line);
        while (l && (line[l-1] == '\n' || line[l-1] == '\r')) line[--l] = 0;
        if (line[0] == '>') {
            if (hdr[0]) scan_seq(hdr, seq, len, min_sc);
            snprintf(hdr, sizeof(hdr), "%s", line);
            len = 0;
        } else {
            if (len + l + 1 > cap) { while (len + l + 1 > cap) cap *= 2; seq = realloc(seq, cap); }
            memcpy(seq + len, line, l);
            len += l;
        }
    }
    if (hdr[0]) scan_seq(hdr, seq, len, min_sc);
    free(seq);
    return 0;
}
