// Read the single READ column emitted by vdb-dump. Store hits outside Git.
#include <cstdint>
#include <iostream>
#include <cstdio>
#include <fstream>
#include <cstring>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;
const uint64_t mask=(1ULL<<42)-1;
static uint8_t val[256], ctrl[1<<22], tar[1<<18];
unordered_set<uint64_t> target,controls;
void addseq(string s,bool main){
    uint64_t x=0; int good=0;
    for(unsigned char c:s){
        if(val[c]>3){good=0;continue;}
        x=((x<<2)+val[c])&mask;
        if(++good<21)continue;
        if(main){tar[x&((1<<18)-1)]=1;target.insert(x);}
        else {ctrl[x&((1<<22)-1)]=1;controls.insert(x);}
    }
}
int main(int argc,char **argv){
 if(argc!=2) return 1;
 memset(val,4,sizeof(val));val['A']=0;val['C']=1;val['G']=2;val['T']=3;
 ifstream f(argv[1]);string g,s;int start;
 while(f>>g>>start>>s){
    addseq(s,g=="LINC03112");string q;
    for(auto i=s.rbegin();i!=s.rend();++i) q+="TGCAN"[val[(int)*i]];
    addseq(q,g=="LINC03112");
 }
 if(target.empty()||controls.empty())return 2;
 char read[256]; long n=0,h=0,c=0;
 setvbuf(stdin,NULL,_IOFBF,1048576);setvbuf(stdout,NULL,_IOFBF,1048576);
 while(fgets(read,sizeof read,stdin)){
   ++n;
   if(n%25000000==0)fprintf(stderr,"processed %ld\n",n);
   if(strlen(read)!=51||read[50]!='\n'){fprintf(stderr,"bad length %ld\n",n);return 3;}
   bool hasT=false,hasC=false;uint64_t x=0; int good=0;
   for(int i=0;i<31;i++){
     unsigned char v=val[(int)read[i]];good=v>3?0:good+1;
     x=((x<<2)+v)&mask;
     if(good<21)continue;
     if(i==23 && ctrl[x&((1<<22)-1)] && controls.count(x))hasC=true;
     if(tar[x&((1<<18)-1)] && target.count(x)){hasT=true;break;}
   }
   if(hasT||hasC){
     if(hasT)++h;else ++c;
     printf("%c\t%ld\t%s",hasT?'T':'C',n,read);
   }
 }
 fprintf(stderr,"done %ld %ld %ld\n",n,h,c);
 return ferror(stdin)||fflush(stdout)||ferror(stdout);
}
