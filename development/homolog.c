#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t idx[65536];
static int b[256];
uint64_t *lookup(uint64_t k){uint64_t i=(k*11400714819323198485ULL)>>48;while(idx[i]&&idx[i]!=k)i=(i+1)&65535;return idx+i;}
static char code[]="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
int search(char*s,int l){
 uint64_t h[3]={0};int x=0,good=0;
 for(int i=0;i<l;i++){
  int u=b[(int)s[i]];if(u==4){good=x=0;continue;}
  x=((x<<2)|u)&63;
  if(++good<3)continue;
  int j=i%3;
  h[j]=((h[j]<<5)|(code[x]&31))&0x7ffffffffULL;
  if(good>=21&&*lookup(h[j]))return 1;
 }return 0;
}
int main(){
 char *refs[]={"MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI","MQPLVSPVTKALLVALFVFAILLILYVILWYICRDADCDHGL"};
 for(int j=0;j<2;j++)for(int i=0;i<=35;i++){
  uint64_t k=0;for(int a=0;a<7;a++)k=k*32+(refs[j][i+a]&31);*lookup(k)=k;}
 for(int i=0;i<256;i++)b[i]=4;
 b['T']=0;b['C']=1;b['A']=2;b['G']=3;
 char s[1024],r[512];long n=0;
 while(fgets(s,sizeof s,stdin)){
 int l=strcspn(s,"\r\n");s[l]=0;if(l>500||l%2)return 2;
 n++;for(int j=0;j<2;j++){
 char*t=s+j*l/2;
 for(int i=0;i<l/2;i++)r[l/2-1-i]="AGTCN"[b[(int)t[i]]];
 if(search(t,l/2)||search(r,l/2)){printf("%ld\t%s\n",n,s);break;}
 }
 if(n%10000000==0)fprintf(stderr,"%ld\n",n);
 }
 fprintf(stderr,"total %ld\n",n);return ferror(stdin)||ferror(stdout);
}
