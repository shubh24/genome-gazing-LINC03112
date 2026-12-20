#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static unsigned char A[1u<<26],B[1u<<26],code[256];
void init(char*s,int rev){
 unsigned v=0;
 for(int i=0;i<8000;i++){
  int p=rev?7999-i:i;
  v=((v<<2)+(rev?3-code[(int)s[p]]:code[(int)s[p]]))&0x3ffffff;
  if(i<12)continue;int j=rev?p:p-12; B[v]=1;
  if(j>=3000&&j+13<=3129)A[v]=1;
 }
}
int main(){
 char ref[8001];FILE*f=fopen("../mouse/window.txt","r");if(fread(ref,1,8000,f)!=8000)return 1;
 code['A']=0;code['C']=1;code['G']=2;code['T']=3;code['N']=4;
 init(ref,0);init(ref,1);
 char*s=NULL;size_t cap=0;ssize_t n;long cnt=0,bases=0;
 while((n=getline(&s,&cap,stdin))>0){
  int a=0,b=0,k=0;unsigned v=0;cnt++;n--;bases+=n;
  for(int j=0;j<n;j++){
   int x=code[(int)s[j]];if(x>=4){k=0;continue;}
   v=((v<<2)+x)&0x3ffffff;
   if(++k>=13){a+=A[v];b+=B[v];}
  }
  if(a>=1||b>=12)printf("%ld %d %d %s",cnt,a,b,s);
 }
 fprintf(stderr,"%ld %ld\n",cnt,bases);
}
