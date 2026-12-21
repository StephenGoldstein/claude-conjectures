#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define K 15
#define MASK ((1U << (2*K)) - 1U)
#define BITSET_BYTES (1ULL << (2*K - 3))
static uint8_t *bset = NULL;
static inline int b2i(char c){ return c=='A'||c=='a'?0:c=='C'||c=='c'?1:c=='G'||c=='g'?2:c=='T'||c=='t'?3:-1; }
static inline void setk(uint32_t km){ bset[km>>3] |= (1U<<(km&7)); }
static inline int hask(uint32_t km){ return (bset[km>>3]>>(km&7))&1; }
static void add_seq(const char *s, size_t n){
    uint32_t f=0,r=0; int run=0;
    for(size_t i=0;i<n;i++){
        int b=b2i(s[i]); if(b<0){run=0;f=0;r=0;continue;}
        f=((f<<2)|(uint32_t)b)&MASK; r=(r>>2)|((uint32_t)(3-b)<<(2*(K-1)));
        if(++run>=K){setk(f);setk(r);}
    }
}
static int count_hits(const char *s, size_t n){
    uint32_t f=0; int run=0, h=0;
    for(size_t i=0;i<n;i++){
        int b=b2i(s[i]); if(b<0){run=0;f=0;continue;}
        f=((f<<2)|(uint32_t)b)&MASK;
        if(++run>=K && hask(f)){ if(++h>=2) return h; }
    }
    return h;
}
static int read4(FILE *fp, char *h, char *s, char *p, char *q, int sz){
    return fgets(h,sz,fp) && fgets(s,sz,fp) && fgets(p,sz,fp) && fgets(q,sz,fp);
}
int main(int argc, char **argv){
    if(argc<4){fprintf(stderr,"usage: %s refs.fna out_R1.fq out_R2.fq < interleaved.fq\n",argv[0]);return 1;}
    bset = calloc(BITSET_BYTES, 1);
    FILE *fp = fopen(argv[1],"r");
    char *buf = malloc(1<<20); size_t cap=1<<20, len=0; char line[65536];
    while(fgets(line,sizeof(line),fp)){
        if(line[0]=='>'){ if(len){add_seq(buf,len);len=0;} }
        else{ size_t l=strlen(line); while(l&&(line[l-1]=='\n'||line[l-1]=='\r'))l--; if(len+l+1>cap){cap*=2;buf=realloc(buf,cap);} memcpy(buf+len,line,l); len+=l; }
    }
    if(len) add_seq(buf,len);
    free(buf); fclose(fp);

    FILE *o1 = fopen(argv[2],"w"), *o2 = fopen(argv[3],"w");
    char h1[1024],s1[2048],p1[1024],q1[2048];
    char h2[1024],s2[2048],p2[1024],q2[2048];
    uint64_t tot=0, kept=0;
    while(read4(stdin,h1,s1,p1,q1,sizeof(s1)) && read4(stdin,h2,s2,p2,q2,sizeof(s2))){
        tot++;
        int c1 = count_hits(s1, strlen(s1));
        int c2 = (c1>=2) ? 0 : count_hits(s2, strlen(s2));
        if(c1>=2 || c2>=2){
            fputs(h1,o1); fputs(s1,o1); fputs(p1,o1); fputs(q1,o1);
            fputs(h2,o2); fputs(s2,o2); fputs(p2,o2); fputs(q2,o2);
            kept++;
        }
        if((tot % 5000000ULL)==0){
            fprintf(stderr,"  %lluM pairs, kept=%llu\n",(unsigned long long)(tot/1000000ULL),(unsigned long long)kept);
            fflush(stderr);
        }
    }
    fprintf(stderr,"DONE: total=%llu pairs, kept=%llu\n",(unsigned long long)tot,(unsigned long long)kept);
    fclose(o1); fclose(o2); return 0;
}
