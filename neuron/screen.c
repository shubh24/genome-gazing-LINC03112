#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
static int table[1<<22];
int main(int argc,char **argv){
 if(argc!=2||strlen(argv[1])!=249)return 1;
 char *r=argv[1],s[512];int b[256]={0};b['T']=1;b['C']=2;b['G']=3;
 for(int j=0;j<=249-11;j++){
 unsigned h=0;for(int i=j;i<j+11;i++)h=(h<<2)|b[(unsigned char)r[i]];
 table[h]=1;}
 long n=0;
 while(fgets(s,sizeof s,stdin)){
 int l=strcspn(s,"\r\n");s[l]=0;n++;
 if(l!=51){fprintf(stderr,"bad length %d record %ld\n",l,n);return 2;}
 unsigned h=0;
 for(int i=0;i<l;i++){
 h=((h<<2)|b[(unsigned char)s[i]])&0x3fffff;
 if(i<10||!table[h])continue;
 char c=s[i+1];s[i+1]=0;char *p=r;
 while((p=strstr(p,s+i-10))!=NULL){
 int d=p-r-i+10;p++;if(d>188||d+l<=60)continue;
 s[i+1]=c;
 int run=0,err=-1;
 for(int k=d<0?-d:0;k<l&&k+d<249;k++){
 if(s[k]!=r[k+d]){run=0;if(err>=0&&k-err>=26){goto hit;}err=k;}
 else if(++run>=21)goto hit;
 if(k>=24&&k+d>=24){
 int bad=0;for(int u=k-24;u<=k&&bad<2;u++)bad+=s[u]!=r[u+d];
 if(bad<=1)goto hit;
 }
 }
 s[i+1]=0;continue;
 hit:printf("%ld\t%d\t%s\n",n,d-60,s);goto next;
 }
 s[i+1]=c;
 }
 next:if(n%25000000==0)fprintf(stderr,"%ld\n",n);
 }
 fprintf(stderr,"total %ld\n",n);return ferror(stdin);
}
