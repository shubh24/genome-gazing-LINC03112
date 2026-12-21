// Enumerate 129-base windows with at least one exact 15-letter tile.
// Usage: hare input.fa.gz <reference DNA 1> <reference DNA 2> >scratch.tsv
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <set>
#include <string>
#include <vector>
#include <zlib.h>

using namespace std;
constexpr int width = 129, flank = 500, tile = 15;
constexpr uint32_t mask = (1u<<(2*tile))-1, quick_mask = (1u<<20)-1;
struct Seed {uint32_t word; int offset; int rev;};
vector<Seed> seeds;
array<uint8_t,quick_mask+1> quick{};
int base(char c) {
    switch(c) {case 'A':return 0; case 'C':return 1; case 'G':return 2; case 'T':return 3; default:return 4;}
}
string rc(string s){
    reverse(s.begin(),s.end());
    for(char &c:s)c="TGCAN"[base(c)];
    return s;
}
void index_dna(string dna){
    assert(dna.size()==width);
    for(int j=0; j<120;j+=tile){
        for(int reverse=0;reverse<=1;reverse++){
            string seed=dna.substr(j,tile);
            if(reverse) seed=rc(seed);
            uint32_t word=0;
            for(char c:seed) {assert(base(c)<4);word=(word<<2)|base(c);}
            seeds.push_back({word,reverse?width-tile-j:j,reverse});
            quick[word&quick_mask]=1;
        }
    }
}
int differences(const string &a, const string &b){
    int n=0;
    for(int j=0;j<width;j++)n+=a[j]!=b[j];
    return n;
}
void search(const string &tag,const string &seq, const string &d1,const string &d2){
    set<pair<int,int>> hits;
    int n=seq.size(),valid=0;
    uint32_t word=0;
    for(int i=0;i<n;i++){
        int x=base(seq[i]);
        if(x>=4){valid=0;word=0;continue;}
        word=((word<<2)|x)&mask;
        ++valid;
        if(valid<tile||!quick[word&quick_mask]) continue;
        for(const auto &s:seeds) if(s.word==word){
            int pos=i+1-tile-s.offset;
            if(pos>=0&&pos+width<=n) hits.insert({pos,s.rev});
        }
    }
    cout<<"S\t"<<tag<<"\t"<<n<<"\t"<<hits.size()<<"\n";
    for(const auto &[pos,rev]:hits){
        string window=seq.substr(pos,width);
        if (rev) window=rc(window);
        int a=differences(window,d1),b=differences(window,d2);
        cout<<"H\t"<<tag<<'\t'<<pos+1<<'\t'<<(rev?"-":"+")<<'\t'<<a<<'\t'<<b;
        if(min(a,b)<=20){
            string before=seq.substr(max(0,pos-flank),min(flank,pos));
            string after=seq.substr(pos+width,flank);
            cout<<'\t'<<(rev?rc(after):before)<<'\t'<<window<<'\t'<<(rev?rc(before):after);
        }
        cout<<'\n';
    }
}
int main(int argc,char **argv){
    assert(argc==4);
    string d1(argv[2]),d2(argv[3]);
    index_dna(d1);index_dna(d2);
    gzFile file=gzopen(argv[1],"rb");
    assert(file);gzbuffer(file,1<<20);
    string tag,seq;
    static char buf[1<<16];
    while(gzgets(file,buf,sizeof(buf))){
        if(buf[0]=='>'){
            if(!tag.empty())search(tag,seq,d1,d2);
            tag=string(buf+1,strcspn(buf+1," \t\r\n"));seq.clear();
        }else{
            for(char *c=buf;*c!='\0';c++)if(*c!='\n'&&*c!='\r')seq.push_back(*c & ~32);
        }
    }
    assert(gzeof(file)&&!tag.empty());search(tag,seq,d1,d2);
    assert(gzclose(file)==Z_OK);
}
