#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>
int main(int argc,char**argv){
 if(argc!=2||strlen(argv[1])!=129)return 1;
 char *ref=argv[1],s[2048],buf[2048]; unsigned char t[256]={0};t['A']=1;t['C']=2;t['T']=3;t['G']=4;
 int idx[65536]={0};
 for(int i=0;i<=108;i++){
 unsigned k=0;for(int j=i;j<i+8;j++)k=(k<<2)+(t[(int)ref[j]]-1);
 idx[k]=1;}
 gzFile z=gzdopen(0,"r");gzbuffer(z,1048576);long n=0;
 while(gzgets(z,buf,sizeof buf)){
 if(buf[0]!='@'||!gzgets(z,s,sizeof s)||!gzgets(z,buf,sizeof buf)||buf[0]!='+'||!gzgets(z,buf,sizeof buf))break;
 int l=strcspn(s,"\r\n");if(strcspn(buf,"\r\n")!=l)break;
 s[l]=0;n++;unsigned k=0;
 for(int i=0;i<l-13;i++){
 k=((k<<2)+t[(int)s[i]]-1)&65535;
 if(i>=7&&idx[k]){
 char c=s[i+14];s[i+14]=0;char *p=strstr(ref,s+i-7);s[i+14]=c;
 if(p){int x=i-7,y=p-ref,m=21;
 while(x+m<l&&y+m<129&&s[x+m]==ref[y+m])m++;
 printf("%ld\t%d\t%d\t%d\t%s\n",n,x,y,m,s);break;}
 }
 }
 }
 int e=0;const char *err=gzerror(z,&e);fprintf(stderr,"records %ld zlib %d %s\n",n,e,err);return gzclose(z)!=Z_OK;
}
