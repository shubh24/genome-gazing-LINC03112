/* Filter for exact 21-base target overlap and control windows. */
#include <assert.h>
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <zlib.h>
#define B 22
#define H (1u<<B)
#define MAXN 9000
#define MASK ((1ull<<42)-1)
typedef struct {uint64_t key; int gene, pos;} Entry;
static Entry controls[H], target[1024];
static char dna[MAXN][300];
static unsigned char codes[256], possible[1<<18];

static inline Entry *look(Entry *tab,int bits,uint64_t key){
    unsigned i=(key*11400714819323198485ull)>>(64-bits);
    while(tab[i].key && tab[i].key!=key) i=(i+1)&((1u<<bits)-1);
    return &tab[i];
}
static inline uint64_t word(const char *s){
    uint64_t v=0;
    for(int i=0;i<21;i++){
        int x=codes[(unsigned char)s[i]];
        if(x>3)return 0;
        v=4*v+x;
    }
    return v+(1ull<<42);
}

int main(int argc,char **argv){
    assert(argc==3);
    memset(codes,255,sizeof(codes));
    codes['A']=0;codes['C']=1;codes['G']=2;codes['T']=3;
    FILE *f=fopen(argv[1],"r");assert(f);
    int ng=0;
    while(ng<MAXN && fscanf(f,"%299s",dna[ng])==1){
        int n=(int)strlen(dna[ng]);
        for(int j=0;j<=n-21;j++){
            uint64_t k=word(dna[ng]+j);assert(k);
            Entry *p;
            if(ng<2){
                possible[k&((1u<<18)-1)]=1;
                p=look(target,10,k);
                assert(!p->key);
            }else p=look(controls,B,k);
            if(p->key) p->gene=-1;
            else *p=(Entry){k,ng,j};
        }
        ng++;
    }
    assert(ng>2 && ng<MAXN);
    fclose(f);
    gzFile z=gzopen(argv[2],"rb"); assert(z);
    gzbuffer(z,1<<20);
    char buf[1024],s[1024]; long reads=0,bases=0,seeds=0;
    while(gzgets(z,buf,1024)){
        assert(buf[0]=='@' && gzgets(z,s,1024) && gzgets(z,buf,1024) && buf[0]=='+' && gzgets(z,buf,1024));
        reads++;
        int n=(int)strcspn(s,"\r\n");s[n]=0;bases+=n;
        if(n<21)continue;
        uint64_t a=0; int valid=0;
        for(int j=0;j<n;j++){
            int x=codes[(unsigned char)s[j]];
            if(x>3){valid=0;a=0;continue;}
            a=((a<<2)+x)&MASK;
            if(++valid<21 || !possible[a&((1u<<18)-1)])continue;
            Entry *p=look(target,10,a+(1ull<<42));
            if(p->key){
                printf("T %d %d %s\n",p->gene,p->pos-j+20,s);seeds++;
                break;
            }
        }
        if(n<25||n>45)continue;
        uint64_t k=word(s+4);if(!k)continue;
        Entry *p=look(controls,B,k);
        int l=p->pos-4;
        if(!p->key||p->gene<2||l<0||l+n>285)continue;
        const char *ref=dna[p->gene]+l;
        int same=!memcmp(ref,s,n);
        int clipped=(n>=30 && !memcmp(ref,s,n-5));
        unsigned tail=0,head=0;
        for(int i=0;i<7;i++){
            head |= (ref[i]==s[i])<<i;
            tail |= (ref[n-1-i]==s[n-1-i])<<i;
        }
        printf("C %d %d %d %d %d %u %u\n",p->gene-2,l-75,n,same,clipped,head,tail);
    }
    assert(gzeof(z) && gzclose(z)==Z_OK);
    printf("N %ld %ld %ld %d\n",reads,bases,seeds,ng-2);
}
