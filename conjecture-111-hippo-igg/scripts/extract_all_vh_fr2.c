#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static char comp[256];
static char cod[64];
static int b2i_tbl[256];

static void init_tbls(void) {
    memset(comp, 'N', 256);
    comp['A']='T'; comp['T']='A'; comp['C']='G'; comp['G']='C';
    comp['a']='T'; comp['t']='A'; comp['c']='G'; comp['g']='C';
    for(int i=0;i<256;i++) b2i_tbl[i] = -1;
    b2i_tbl['A']=b2i_tbl['a']=0; b2i_tbl['C']=b2i_tbl['c']=1;
    b2i_tbl['G']=b2i_tbl['g']=2; b2i_tbl['T']=b2i_tbl['t']=3;
    const char *tbl = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    // Standard genetic code indexed by (b0<<4)|(b1<<2)|b2 with A=0,C=1,G=2,T=3:
    // Let's fill explicitly for zero bugs!
    const char *bases = "ACGT";
    const char *aa_map[64] = {
        "K","N","K","N", "T","T","T","T", "R","S","R","S", "I","I","M","I",
        "Q","H","Q","H", "P","P","P","P", "R","R","R","R", "L","L","L","L",
        "E","D","E","D", "A","A","A","A", "G","G","G","G", "V","V","V","V",
        "*","Y","*","Y", "S","S","S","S", "*","C","W","C", "L","F","L","F"
    };
    (void)tbl; (void)bases;
    for(int i=0;i<64;i++) cod[i] = aa_map[i][0];
}

static void revcomp(const char *s, char *out, int n) {
    for(int i=0;i<n;i++) out[i] = comp[(unsigned char)s[n-1-i]];
    out[n] = '\0';
}

static void translate(const char *s, int n, int f, char *aa, int *alen) {
    int k = 0;
    for(int i=f; i+2<n; i+=3) {
        int b0=b2i_tbl[(unsigned char)s[i]], b1=b2i_tbl[(unsigned char)s[i+1]], b2=b2i_tbl[(unsigned char)s[i+2]];
        aa[k++] = (b0<0||b1<0||b2<0) ? 'X' : cod[(b0<<4)|(b1<<2)|b2];
    }
    aa[k] = '\0'; *alen = k;
}

// Match broad FR2: W X R Q X X G X X X X X X X (14 aa: 36..49), OR FR3 (RFT / YYCAR / DTAVYYC / WG.GT)
static int has_fr2_or_vh(const char *s, int n, int *is_fr2) {
    char rc[512], aa[200];
    int alen;
    revcomp(s, rc, n);
    const char *strands[2] = {s, rc};
    int found_vh = 0;
    *is_fr2 = 0;
    for(int st=0; st<2; st++) {
        for(int f=0; f<3; f++) {
            translate(strands[st], n, f, aa, &alen);
            for(int i=0; i<=alen-14; i++) {
                // Broad FR2: W[36] X[37] R[38] Q[39] X[40] [PGAS][41] G[42] ...
                if(aa[i]=='W' && aa[i+2]=='R' && aa[i+3]=='Q' && (aa[i+6]=='G' || aa[i+5]=='P')) {
                    *is_fr2 = 1; return 1;
                }
            }
            // Also catch FR3/CDR2 bridging reads: RFTI / RFTV / RFTL / YYC / WGQG / WGKG / WGPG / D[NS]AK / TVSS
            for(int i=0; i<=alen-5; i++) {
                if((aa[i]=='R' && aa[i+1]=='F' && aa[i+2]=='T' && (aa[i+3]=='I'||aa[i+3]=='V'||aa[i+3]=='L'||aa[i+3]=='M')) ||
                   (aa[i]=='Y' && aa[i+1]=='Y' && aa[i+2]=='C') ||
                   (aa[i]=='Y' && aa[i+1]=='F' && aa[i+2]=='C') ||
                   (aa[i]=='A' && aa[i+1]=='D' && aa[i+2]=='S' && aa[i+3]=='V') ||
                   (aa[i]=='D' && (aa[i+1]=='N'||aa[i+1]=='S'||aa[i+1]=='T') && aa[i+2]=='A' && aa[i+3]=='K') ||
                   (aa[i]=='T' && aa[i+1]=='A' && aa[i+2]=='V' && aa[i+3]=='Y') ||
                   (aa[i]=='M' && aa[i+1]=='N' && aa[i+2]=='S' && aa[i+3]=='L')) {
                    found_vh = 1;
                }
            }
        }
    }
    return found_vh;
}

int main(int argc, char **argv) {
    init_tbls();
    FILE *f1 = fopen(argv[1], "r"), *f2 = fopen(argv[2], "r");
    FILE *o_fr2 = fopen(argv[3], "w"), *o_vh = fopen(argv[4], "w");
    char h1[512], s1[512], p1[512], q1[512];
    char h2[512], s2[512], p2[512], q2[512];
    long tot=0, n_fr2=0, n_vh=0;
    while(fgets(h1,512,f1)&&fgets(s1,512,f1)&&fgets(p1,512,f1)&&fgets(q1,512,f1) &&
          fgets(h2,512,f2)&&fgets(s2,512,f2)&&fgets(p2,512,f2)&&fgets(q2,512,f2)) {
        tot++;
        int l1=strlen(s1); while(l1 && (s1[l1-1]=='\n'||s1[l1-1]=='\r')) s1[--l1]=0;
        int l2=strlen(s2); while(l2 && (s2[l2-1]=='\n'||s2[l2-1]=='\r')) s2[--l2]=0;
        int fr2_1=0, fr2_2=0;
        int vh1 = has_fr2_or_vh(s1, l1, &fr2_1);
        int vh2 = has_fr2_or_vh(s2, l2, &fr2_2);
        if(fr2_1 || fr2_2) {
            fprintf(o_fr2, "%s\t%s\n", s1, s2);
            n_fr2++;
        }
        if(vh1 || vh2) {
            fprintf(o_vh, "%s\t%s\n", s1, s2);
            n_vh++;
        }
    }
    fprintf(stderr, "Scanned %ld pairs | FR2 pairs=%ld | VH(FR2+CDR2+FR3) pairs=%ld\n", tot, n_fr2, n_vh);
    fclose(f1); fclose(f2); fclose(o_fr2); fclose(o_vh);
    return 0;
}
