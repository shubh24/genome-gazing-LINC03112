/* Count occurrences of target 27-mers and their single-letter alternatives.
   Arguments: filename containing 27-mers, one per line. Genome on stdin. */
#include <stdio.h>
#include <stdint.h>
#include <assert.h>
#include <string.h>
#define N 27
#define MASK ((1ULL<<(N*2))-1)
#define BUCKETS (1<<20)
#define MAX 1000
typedef struct { uint64_t code; int num, next, diff; } Key;
static Key indexset[MAX*2*(3*N+1)+1];
static int used, head[BUCKETS];
static uint64_t counts[MAX][2];
static unsigned char d[256];
static int bucket(uint64_t t){return (t*0x9e3779b97f4a7c15ULL)>>(64-20);}
static void add(uint64_t t, int num, int diff){
 int b=bucket(t);
 indexset[++used]=(Key){t,num,head[b],diff};
 head[b]=used;
}
int main(int argc,char**argv){
 assert(argc==2);
 memset(d,255,sizeof(d)); d['A']=0;d['C']=1;d['G']=2;d['T']=3;
 FILE *k=fopen(argv[1],"r"); assert(k); int n=0;
 char word[64];
 while(fscanf(k,"%63s",word)==1){
  assert(n<MAX && strlen(word)==N);
  uint64_t u=0,r=0;
  for(int j=0;j<N;++j){
   unsigned a=d[(unsigned char)word[j]]; assert(a<4);
   u=(u<<2)|a; r|=(3ULL-a)<<(2*j);
  }
  for(int v=0;v<2;++v){
   uint64_t t=v?r:u;
   add(t,n,0);
   for(int j=0;j<N;++j)for(uint64_t z=1;z<4;++z)add(t^(z<<(2*j)),n,1);
  }
  ++n;
 }
 fclose(k);
 unsigned char buf[65536]; size_t nread;
 uint64_t t=0,total=0;int good=0;
 while((nread=fread(buf,1,sizeof(buf),stdin))){
  for(size_t j=0;j<nread;++j){
   unsigned b=d[buf[j]];
   if(b>3){t=0;good=0;continue;}
   t=((t<<2)|b)&MASK;
   if(++good<N)continue;
   ++total;
   for(int i=head[bucket(t)];i;i=indexset[i].next){
    Key a=indexset[i];
    if(a.code==t)++counts[a.num][a.diff];
   }
  }
 }
 assert(!ferror(stdin));
 printf("%llu\n",(unsigned long long)total);
 for(int i=0;i<n;++i)printf("%llu %llu\n",(unsigned long long)counts[i][0],(unsigned long long)counts[i][1]);
 return 0;
}
