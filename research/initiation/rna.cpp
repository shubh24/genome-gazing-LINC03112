#include <cstdio>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <fstream>
#include <string>
#include <unordered_set>
using namespace std;
const uint64_t mask=(1ULL<<62)-1;
static unsigned char vals[256], bits[1<<17];
unordered_set<uint64_t> words;
void add(string s){
    uint64_t h=0;int n=0;
    for(auto ch:s){
        int code=vals[(int)ch];
        n=(code<4?n+1:0);h=((h<<2)+code)&mask;
        if(n>=31){bits[h&131071]=1;words.insert(h);}
    }
}
int main(int argc,char** argv){
    if(argc!=2)return 1;
    memset(vals,4,sizeof(vals));string letters="ACGT";
    for(int i=0;i<4;i++)vals[(int)letters[i]]=i;
    ifstream src(argv[1]);string chrom,seq;int start;
    src>>chrom>>start>>seq;
    if(chrom!="LINC03112"||start!=457||seq.size()!=768)return 2;
    add(seq);string rev;for(auto i=seq.rbegin();i!=seq.rend();++i)rev+=letters[3-vals[(int)*i]];add(rev);
    long n=0,bases=0,c=0;char line[512];
    while(fgets(line,sizeof(line),stdin)){
        int l=strcspn(line,"\n\r");
        if(l>=511)return 3;
        ++n;bases+=l;
        uint64_t h=0;int good=0;
        for(int i=0;i<l;i++){
            int a=vals[(int)line[i]];
            good=(a<4?good+1:0);h=((h<<2)+a)&mask;
            if(good>=31&&bits[h&131071]&&words.count(h)){printf("%ld\t%s",n,line);++c;break;}
        }
    }
    fprintf(stderr,"rna %ld %ld %ld\n",n,bases,c);
    return ferror(stdin)||fflush(stdout)||ferror(stdout);
}
