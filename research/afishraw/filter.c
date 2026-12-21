/* Read one sequence per line. Match 27 letters to an exact coding control
   or to either target allowing one substitution for the secondary check.
   Save only temporary candidates, which are checked against the entire insert. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <assert.h>
#define BITS 22
#define NKEY (1<<BITS)
#define MAXKEY 4000000
typedef struct {uint64_t seq; int id,off,group,next;} Key;
static Key entries[MAXKEY];
static int used=0,table[NKEY];
static unsigned char map[256];

static inline int bucket(uint64_t code){
    return (code*0x9e3779b97f4a7c15ULL)>>(64-BITS);
}
static void index_word(uint64_t code,int id,int off,int group){
    int k=bucket(code);
    assert(used+1<MAXKEY);
    entries[++used]=(Key){code,id,off,group,table[k]};
    table[k]=used;
}
static inline uint64_t word(char* s){
    uint64_t code=0;
    for(int j=0;j<27;++j){
        unsigned y=map[(unsigned char)s[j]];
        if(y>3)return UINT64_MAX;
        code=(code<<2)|y;
    }
    return code;
}
int main(int argc, char **argv){
    assert(argc==3);
    memset(map,255,sizeof(map)); map['A']=0;map['C']=1;map['G']=2;map['T']=3;
    FILE *f=fopen(argv[1],"r");assert(f);
    int id,left,n; char name[64],partition[64],seq[100000];
    while(fscanf(f,"%d%63s%63s%d%d%99999s",&id,name,partition,&left,&n,seq)==6){
        int L=(int)strlen(seq);
        int g=!strcmp(name,"inside")?0:(!strcmp(name,"end")?1:2);
        for(int j=0;j+27<=L;++j){
            uint64_t code=word(seq+j);
            assert(code!=UINT64_MAX);
            index_word(code,id,j,g);
            if(g==2&&strcmp(name,"dhrsx")!=0){
                for(int k=0;k<27;++k)for(uint64_t b=1;b<=3;++b)
                    index_word(code^(b<<(2*k)),id,j,g);
            }
        }
    }
    assert(feof(f));fclose(f);
    fprintf(stderr,"%d indexed keys\n",used);
    long total=0,invalid=0,uncertain[3]={0},hits[3]={0};
    while(fgets(seq,sizeof(seq),stdin)){
        size_t L=strcspn(seq,"\r\n");
        seq[L]='\0';++total;
        if(L<27){++invalid;continue;}
        uint64_t code=word(seq);
        if(code==UINT64_MAX){++invalid;continue;}
        int j=table[bucket(code)];
        if(!j)continue;
        int match[3]={0,0,0};
        for(;j;j=entries[j].next){
            if(entries[j].seq!=code)continue;
            int g=entries[j].group;
            match[g]=match[g]?-1:j;
        }
        for(int g=0;g<3;++g){
            int k=match[g];
            if(k<0)++uncertain[g];
            else if(k>0){
                ++hits[g];
                printf("%d\t%d\t%s\n",entries[k].id,entries[k].off,seq);
            }
        }
    }
    assert(!ferror(stdin)&&!ferror(stdout));
    FILE *out=fopen(argv[2],"w");assert(out);
    fprintf(out,"raw_reads,short_or_ambiguous_prefix,inside,end,target,multiple_inside,multiple_end,multiple_target\n");
    fprintf(out,"%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld\n",total,invalid,hits[0],hits[1],hits[2],uncertain[0],uncertain[1],uncertain[2]);
    fclose(out);
    fprintf(stderr,"Total %ld. Candidate rows: %ld %ld %ld\n",total,hits[0],hits[1],hits[2]);
    return 0;
}
