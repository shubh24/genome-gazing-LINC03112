// Count exact 21-base occurrences on either strand across hg38.2bit sequences.
// The supplied UCSC file has little-endian integers and 0=T,1=C,2=A,3=G.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <cstring>
#include <algorithm>
#include <map>
#include <fstream>
#include <iostream>
#include <cassert>
#include <unordered_map>
using namespace std;
struct Info{int xy=0,other=0,refs=0;};
static int value[256];
const uint64_t mask=(1ULL<<42)-1;
static uint8_t flag[1<<24];
const unsigned filtermask=(1<<24)-1;
static unordered_map<uint64_t,Info> keys;
void add(string s){
  uint64_t n=0;int ok=0;
  for(unsigned char c:s){
    if(value[c]==4){ok=0;continue;}
    n=((n<<2)+value[c])&mask;
    if(++ok<21)continue;
    keys[n].refs++;
    flag[n&filtermask]=1;
  }
}
uint32_t readInt(ifstream &f){
 uint32_t n;f.read((char*)&n,4);assert(f);return n;
}
int main(int argc,char**argv){
 assert(argc==3);
 fill_n(value,256,4);string dna="TCAG";
 for(int i=0;i<4;i++)value[(int)dna[i]]=i;
 ifstream r(argv[1]);string gene,s;int start;
 while(r>>gene>>start>>s){
   add(s);string rev;for(auto i=s.rbegin();i!=s.rend();i++)rev+=(value[(int)*i]==4?'N':dna[value[(int)*i]^2]);
   add(rev);
 }
 assert(keys.size()>1000);
 ifstream genome(argv[2],ios::binary);
 assert(readInt(genome)==0x1a412743);assert(readInt(genome)==0);
 unsigned count=readInt(genome);readInt(genome);
 vector<pair<string,unsigned>> seqs;
 for(unsigned i=0;i<count;i++){
   int n=genome.get();assert(n>0);string name(n,' ');genome.read(&name[0],n);
   seqs.emplace_back(name,readInt(genome));
 }
 int64_t total=0;
 for(auto &p:seqs){
   genome.seekg(p.second);unsigned n=readInt(genome),k=readInt(genome);
   vector<unsigned> starts(k+1),len(k+1);
   for(unsigned i=0;i<k;i++)starts[i]=readInt(genome);
   for(unsigned i=0;i<k;i++)len[i]=readInt(genome);
   starts[k]=n;
   unsigned soft=readInt(genome); genome.seekg(8*soft+4,ios::cur);
   vector<unsigned char> a((n+3)/4);genome.read((char*)a.data(),a.size());assert(genome);
   total+=n;
   bool sex=p.first=="chrX"||p.first=="chrY";
   unsigned prev=0;
   for(unsigned j=0;j<=k;j++){
     uint64_t x=0;
     for(unsigned i=prev;i<starts[j];i++){
       x=((x<<2)+((a[i>>2]>>(6-2*(i&3)))&3))&mask;
       if(!flag[x&filtermask]||i-prev<20)continue;
       auto it=keys.find(x); if(it==keys.end())continue;
       if(sex && i>=2583843+20 && i<2584611)it->second.xy++;
       else it->second.other++;
     }
     prev=starts[j]+len[j];
   }
 }
 cerr<<count<<" sequences "<<total<<" bases "<<keys.size()<<" keys\n";
 vector<uint64_t> ordered;for(auto &kv:keys)ordered.push_back(kv.first);sort(ordered.begin(),ordered.end());
 for(uint64_t code:ordered){
   string word(21,' ');uint64_t n=code;
   for(int j=20;j>=0;j--){word[j]=dna[n&3];n>>=2;}
   auto val=keys.at(code);cout<<word<<'\t'<<val.refs<<'\t'<<val.xy<<'\t'<<val.other<<'\n';
 }
}
