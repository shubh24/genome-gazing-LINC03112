// All uninterrupted 42-residue windows on either strand.
// Reuse the little-endian UCSC 2bit reader and strand convention from E083.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
const string A="MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI";
const string standard="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
string assembly,chrom;
struct Best {
    uint64_t histogram[43]={};
    int high=-1;
    string contig,segment;
    int first=0,last=0,step=1;
    void count(int value,const char* seq,int pos,int direction){
        histogram[value]++;
        if(value>high){
            high=value;
            contig=chrom;
            segment.assign(seq,42);
            first=pos+1;
            last=pos+direction*125+1;
            step=direction;
        }
    }
    void print(const string &test){
        if(high<0)return;
        for(int k=0;k<=high;k++)if(histogram[k])
            cout<<assembly<<','<<test<<','<<k<<','<<histogram[k]<<'\n';
        cerr<<assembly<<','<<test<<','<<high<<','<<histogram[high]<<','<<contig<<','
            <<min(first,last)<<','<<max(first,last)<<','<<(step>0?'+':'-')<<','<<segment<<'\n';
    }
};
Best all,startstop;
void search(const string &s,int first,int step){
    int previous=-1;
    for(int i=0;i<(int)s.size();i++){
        if(s[i]=='*'){previous=i;continue;}
        if(i-previous<42)continue;
        int j=i-41;
        const char *x=s.data()+j;
        unsigned char v=0;
        for(int k=0;k<42;k++)v+=x[k]==A[k];
        const int pos=first+3*j*step;
        if(v>=32) cerr<<assembly<<",hit,"<<(int)v<<','<<(x[0]=='M' && i+1<(int)s.size() && s[i+1]=='*')<<','<<chrom<<','<<min(pos,pos+125*step)+1<<','<<max(pos,pos+125*step)+1<<','<<(step>0?'+':'-')<<','<<s.substr(j,42)<<'\n';
        all.count(v,x,pos,step);
        if(x[0]=='M' && i+1<(int)s.size() && s[i+1]=='*')
            startstop.count(v,x,pos,step);
    }
}
uint32_t number(ifstream &f){
    uint32_t n;
    f.read((char*)&n,4);
    assert(f);
    return n;
}
int main(int argc,char**argv){
    assert(argc==3 && A.size()==42);
    assembly=argv[1];
    ifstream genome(argv[2],ios::binary);
    assert(number(genome)==0x1a412743 && number(genome)==0);
    unsigned nseq=number(genome);
    number(genome);
    vector<pair<string,unsigned>> records;
    for(unsigned k=0;k<nseq;k++){
        int n=genome.get();
        assert(n>0);
        string ref(n,' ');
        genome.read(ref.data(),n);
        records.emplace_back(ref,number(genome));
    }
    for(const auto &r:records){
        chrom=r.first;
        genome.seekg(r.second);
        unsigned n=number(genome),k=number(genome);
        vector<unsigned> starts(k+1),lengths(k+1);
        for(unsigned i=0;i<k;i++)starts[i]=number(genome);
        for(unsigned i=0;i<k;i++)lengths[i]=number(genome);
        starts[k]=n;
        unsigned soft=number(genome);
        genome.seekg(8*soft+4,ios::cur);
        vector<unsigned char> dna((n+3)/4);
        genome.read((char*)dna.data(),dna.size());
        assert(genome);
        // Nuclear sequences only. Human and both fish mitochondrial contigs.
        if(chrom=="chrM" || chrom=="NC_002639.1" || chrom=="NC_001626.1")continue;
        string rev(64,' ');
        for(int b=0;b<64;b++)rev[b]=standard[(((b&3)<<4)|(b&12)|(b>>4))^42];
        auto base=[&](int i){return (dna[i>>2]>>(6-2*(i&3)))&3;};
        unsigned left=0;
        for(unsigned j=0;j<=k;j++){
            int right=starts[j];
            assert(left<=starts[j] && starts[j]+lengths[j]<=n);
            for(int shift=0;shift<3;shift++){
                int l=left+shift, m=(right-l)/3;
                if(m<42)continue;
                string plus(m,' '),minus(m,' ');
                for(int a=0,i=l;a<m;a++,i+=3){
                    int index=base(i)*16+base(i+1)*4+base(i+2);
                    plus[a]=standard[index];minus[m-a-1]=rev[index];
                }
                search(plus,l,1);
                search(minus,l+3*m-1,-1);
            }
            left=starts[j]+lengths[j];
        }
    }
    all.print("continuous");startstop.print("start_stop");
}
