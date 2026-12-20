#include <stdio.h>
#include <string.h>
#include <stdint.h>
#include <zlib.h>
typedef struct{uint64_t key; int type,g,d;} entry;
entry T[1<<21];
entry* get(char*s,int insert){
 uint64_t x=1;
 for(int i=0;i<21;i++){
 if(s[i]=='N')return T; x=x*4+((s[i]>>1)&3);}
 unsigned a=1+((x*11400714819323198485ull)>>44);
 while(T[a].key && T[a].key!=x){a=(a+1)&((1<<21)-1);if(!a)a++;}
 if(insert)T[a].key=x;return T+a;
}
int main(){
 FILE*f=fopen("ctrl.tsv","r");char s[1024],buf[1024];int cat,g,d;
 while(fscanf(f,"%s%d%d%d",s,&cat,&g,&d)==4){
 entry*t=get(s,1); t->type=t->type?-1:cat+1;t->g=g;t->d=d;}
 gzFile z=gzdopen(0,"r");long n=0;
 while(gzgets(z,buf,1024)&&gzgets(z,s,1024)&&gzgets(z,buf,1024)&&gzgets(z,buf,1024)){
 n++;if(strlen(s)<28)continue;entry*t=get(s+6,0);if(t==T || t->type<=0)continue;
 char*end=strstr(s+27,"ATCGTA");
 if(end)printf("%d %d %d %ld %s",t->type,t->g,t->d,end-s,s);
 }
 fprintf(stderr,"%ld\n",n);
}
