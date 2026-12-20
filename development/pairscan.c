#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
typedef struct {uint64_t code; unsigned flags;} hit;
static hit tbl[65536];
static int map[256];
static hit *slot(uint64_t code){
 unsigned k=(code*11400714819323198485ULL)>>48;
 while(tbl[k].flags && tbl[k].code!=code) k=(k+1)&65535;
 return &tbl[k];
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 for(int i=0;i<256;i++)map[i]=4;
 map['A']=0;map['C']=1;map['G']=2;map['T']=3;
 FILE *f=fopen(argv[1],"r");if(!f)return 3;
 char s[512];unsigned flag;
 while(fscanf(f,"%u %511s",&flag,s)==2){
  if(strlen(s)!=21)return 4;
  uint64_t code=0;for(int i=0;i<21;i++){int v=map[(unsigned char)s[i]];if(v==4)return 5;code=(code<<2)|v;}
  hit *t=slot(code);t->code=code;t->flags|=flag;
 }
 fclose(f);long n=0;
 while(fgets(s,sizeof s,stdin)){
  int len=strcspn(s,"\r\n");if(len!=98&&len!=100)return 6;n++;s[len]=0;unsigned found=0;int good=0;
  uint64_t code=0;
  for(int i=0;i<len;i++){if(i==len/2){good=0;code=0;}int x=map[(unsigned char)s[i]];if(x==4){good=0;code=0;continue;}
   code=((code<<2)|x)&((1ULL<<42)-1);
   if(++good>=21)found|=slot(code)->flags;
  }
  if(found)printf("%ld\t%u\t%s\n",n,found,s);
  if(n%50000000==0)fprintf(stderr,"%ld\n",n);
 }
 fprintf(stderr,"total %ld\n",n);return ferror(stdin)||ferror(stdout);
}
