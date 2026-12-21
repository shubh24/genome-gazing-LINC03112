// Exhaustive six-frame substring search on unambiguous GRCh38 sequence.
// Two-bit layout follows E058. Use a three-amino-acid filter, then verify each full match.
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;

uint32_t number(ifstream &f){
    uint32_t n;
    f.read((char*)&n,4);
    assert(f);
    return n;
}
struct Query {string id, seq;};
vector<Query> queries;
int letter(int a){return a=='I'?'L':a;}
int seed(const char *x){
    return ((letter(x[0])&31)<<10)|((letter(x[1])&31)<<5)|(letter(x[2])&31);
}
array<vector<int>,32768> prefix;
uint64_t tested=0;
void search(const string &name,const string &aa,int pos,int strand){
    int n=aa.size();
    tested+=n;
    for(int i=0;i<=n-3;i++){
        const auto &indices=prefix[seed(aa.data()+i)];
        if(indices.empty())continue;
        for(auto k:indices){
            const auto &q=queries[k];
            int len=q.seq.size();
            if(i+len>n)continue;
            int j=0;
            for(;j<len;j++)if(letter(aa[i+j])!=letter(q.seq[j]))break;
            if(j<len)continue;
            int first=pos+strand*3*i;
            int last=first+strand*(3*len-1);
            cout<<q.id<<','<<name<<','<<min(first,last)+1<<','<<max(first,last)+1
                <<','<<(strand>0?'+':'-')<<','<<aa.substr(i,len)<<','
                <<(i?aa[i-1]:'?')<<','<<(i+len<n?aa[i+len]:'?')<<'\n';
        }
    }
}
int main(int argc,char**argv){
    assert(argc==3);
    ifstream qfile(argv[1]);
    string id,query;
    while(qfile>>id>>query){
        assert(query.size()>=8);
        prefix[seed(query.data())].push_back(queries.size());
        queries.push_back({id,query});
    }
    assert(!queries.empty());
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
    cout<<"query,chrom,low1,high1,strand,sequence,before,after\n";
    uint64_t bases=0,callable=0;
    for(const auto &r:records){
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
        bases+=n;
        string code="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
        if(r.first=="chrM"){code[14]='W';code[34]='M';code[46]=code[47]='*';}
        // Table order T,C,A,G. A complement switches bit 1.
        string rev(64,' ');
        for(int b=0;b<64;b++)rev[b]=code[(((b&3)<<4)|(b&12)|(b>>4))^42];
        auto base=[&](int i){return (dna[i>>2]>>(6-2*(i&3)))&3;};
        unsigned left=0;
        for(unsigned j=0;j<=k;j++){
            int right=starts[j];
            assert(left<=starts[j] && starts[j]+lengths[j]<=n);
            callable+=right-left;
            for(int shift=0;shift<3;shift++){
                int l=left+shift;
                int m=(right-l)/3;
                if(m<8)continue;
                string plus(m,' '),minus(m,' ');
                for(int a=0,i=l;a<m;a++,i+=3){
                    int index=base(i)*16+base(i+1)*4+base(i+2);
                    plus[a]=code[index];minus[m-a-1]=rev[index];
                }
                search(r.first,plus,l,1);
                search(r.first,minus,l+3*m-1,-1);
            }
            left=starts[j]+lengths[j];
        }
    }
    cerr<<"sequences,total_bases,unambiguous_bases,translated_triplets_checked\n"
        <<nseq<<','<<bases<<','<<callable<<','<<tested<<'\n';
}
