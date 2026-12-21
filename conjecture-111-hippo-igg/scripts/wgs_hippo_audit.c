#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char rc_char(char c){
    switch(c){case 'A':return 'T';case 'C':return 'G';case 'G':return 'C';case 'T':return 'A';default:return 'N';}
}
static void revcomp(const char *s, char *out, size_t n){
    for(size_t i=0;i<n;i++) out[i] = rc_char(s[n-1-i]);
    out[n]=0;
}

typedef struct { const char *name; const char *seq; char rseq[64]; int cnt; double ka_sum; } Probe;

static Probe probes[] = {
    {"H1_CH1_DEL_BKPT", "CCTGCCAACACCAGGCCCTGCCCT", "", 0, 0},
    {"H1_HNG_GT2AT",    "CCAAATGCCCAGATAATTCAACCG", "", 0, 0},
    {"H1_CH2_A93",      "CACCTGCTTAGTGGTGGATG",     "", 0, 0},
    {"H1_CH2_P329Q",    "AAGGGCCTCCAGGCCCCCAT",     "", 0, 0},
    {"G2G6_CH2_P329",   "AAGGGCCTCCCGGCCCCCAT",     "", 0, 0},
    {"G4_CH2_A327P",    "AAAGCCCTCCCAGCCCCCAT",     "", 0, 0},
    {"G1_CH2_CORE",     "GTCACCTGCATGGTGGTGGACC",   "", 0, 0},
    {"G1_CH2_FS_EXON",  "GTCTTCAGCTTCCCCCCAAAACC",  "", 0, 0},
    {"G1_HNG1_DKI",     "TCTCTCTGCAGACAAAATATGCCC", "", 0, 0},
    {"G1_HNG_REPEAT",   "CCCCAGCTGCCCCAGCTGCCCCAG", "", 0, 0},
    {"VH_C47_TGT",      "GGGCTGGAGTGTCTTGG",        "", 0, 0},
    {"VH_C47_TGC",      "GGGCTGGAGTGCCTTGG",        "", 0, 0},
    {"VH_C47_CTC",      "GGGCTCGAGTGTCTTGG",        "", 0, 0},
    {"VH_E44C47_GAG",   "GGAGCTGGAGTGTCTTGG",       "", 0, 0},
    {"VH_E44C47_GAA",   "GGAACTGGAGTGTCTTGG",       "", 0, 0},
    {"VH_E44C47_GAG2",  "GGAGCTGGAGTGCCTTGG",       "", 0, 0},
    {"VH_W47_TGG",      "GGGCTGGAGTGGCTTGG",        "", 0, 0},
    {"VH_W47_GCC",      "GGCCTGGAGTGGCTTGG",        "", 0, 0},
    {"VH_Y47_TAC",      "GGGCTGGAGTACCTTGG",        "", 0, 0},
    {"TMEM121_CTRL",    "TCATGGGCAGCATGGCGGTCATG",  "", 0, 0},
    {NULL, NULL, "", 0, 0}
};

static double parse_ka(const char *hdr){
    const char *p = strstr(hdr, "ka:f:");
    return p ? atof(p+5) : 1.0;
}

int main(void){
    int np = 0;
    for(int i=0; probes[i].name; i++){
        revcomp(probes[i].seq, probes[i].rseq, strlen(probes[i].seq));
        np++;
    }
    size_t cap = 1<<20, len = 0;
    char *buf = malloc(cap);
    char line[65536]; double ka = 1.0; int have = 0;
    while(fgets(line, sizeof(line), stdin)){
        if(line[0]=='>'){
            if(have && len>0){
                buf[len]=0;
                for(int i=0;i<np;i++){
                    if(strstr(buf, probes[i].seq) || strstr(buf, probes[i].rseq)){
                        probes[i].cnt++; probes[i].ka_sum += ka;
                    }
                }
            }
            ka = parse_ka(line); len = 0; have = 1;
        } else {
            size_t l = strlen(line);
            while(l && (line[l-1]=='\n'||line[l-1]=='\r')) l--;
            if(len + l + 1 > cap){ cap *= 2; buf = realloc(buf, cap); }
            memcpy(buf + len, line, l); len += l;
        }
    }
    if(have && len>0){
        buf[len]=0;
        for(int i=0;i<np;i++){
            if(strstr(buf, probes[i].seq) || strstr(buf, probes[i].rseq)){
                probes[i].cnt++; probes[i].ka_sum += ka;
            }
        }
    }
    for(int i=0;i<np;i++){
        printf("%-18s\t%4d\t%8.1f\n", probes[i].name, probes[i].cnt, probes[i].ka_sum);
    }
    return 0;
}
