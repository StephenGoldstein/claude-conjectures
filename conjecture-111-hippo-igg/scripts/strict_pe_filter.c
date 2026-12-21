#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define K 15
#define MASK ((1U<<(2*K))-1U)
#define BYTES (1ULL<<(2*K-3))
static uint8_t *bs;
static inline int b2i(char c){return c=='A'||c=='a'?0:c=='C'||c=='c'?1:c=='G'||c=='g'?2:c=='T'||c=='t'?3:-1;}
static void add_s(const char *s, size_t n){uint32_t f=0,r=0;int run=0;for(size_t i=0;i<n;i++){int b=b2i(s[i]);if(b<0){run=0;f=0;r=0;continue;}f=((f<<2)|b)&MASK;r=(r>>2)|((uint32_t)(3-b)<<(2*(K-1)));if(++run>=K){bs[f>>3]|=1U<<(f&7);bs[r>>3]|=1U<<(r&7);}}}
static int cnt_h(const char *s, size_t n, int th){uint32_t f=0;int run=0,h=0;for(size_t i=0;i<n;i++){int b=b2i(s[i]);if(b<0){run=0;f=0;continue;}f=((f<<2)|b)&MASK;if(++run>=K && ((bs[f>>3]>>(f&7))&1)){if(++h>=th)return h;}}return h;}
int main(int argc, char **argv){
    int th = atoi(argv[6]);
    bs = calloc(BYTES,1);
    FILE *fp=fopen(argv[1],"r"); char *buf=malloc(1<<20); size_t cap=1<<20,len=0; char line[65536];
    while(fgets(line,sizeof(line),fp)){if(line[0]=='>'){if(len){add_s(buf,len);len=0;}}else{size_t l=strlen(line);while(l&&(line[l-1]=='\n'||line[l-1]=='\r'))l--;if(len+l+1>cap){cap*=2;buf=realloc(buf,cap);}memcpy(buf+len,line,l);len+=l;}}
    if(len)add_s(buf,len); fclose(fp);
    FILE *i1=fopen(argv[2],"r"),*i2=fopen(argv[3],"r"),*o1=fopen(argv[4],"w"),*o2=fopen(argv[5],"w");
    char h1[512],s1[512],p1[512],q1[512],h2[512],s2[512],p2[512],q2[512];
    uint64_t tot=0,kept=0;
    while(fgets(h1,512,i1)&&fgets(s1,512,i1)&&fgets(p1,512,i1)&&fgets(q1,512,i1)&&fgets(h2,512,i2)&&fgets(s2,512,i2)&&fgets(p2,512,i2)&&fgets(q2,512,i2)){
        tot++;
        if(cnt_h(s1,strlen(s1),th)>=th || cnt_h(s2,strlen(s2),th)>=th){
            fputs(h1,o1);fputs(s1,o1);fputs(p1,o1);fputs(q1,o1);
            fputs(h2,o2);fputs(s2,o2);fputs(p2,o2);fputs(q2,o2); kept++;
        }
    }
    fprintf(stderr,"Strict filter (th=%d): %llu -> %llu pairs\n",th,(unsigned long long)tot,(unsigned long long)kept);
    return 0;
}
