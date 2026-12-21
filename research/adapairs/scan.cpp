// E126. Exact matches of 30- and 31-letter inserts in the sense direction.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <zlib.h>
using namespace std;
using u64 = uint64_t;
using u32 = uint32_t;
const u32 CAP=1u<<26, MASK=CAP-1, AMBIG=1u<<31;
const u64 MASK30=(1ull<<60)-1;
struct Gene {int id; u32 begin,end;};
struct Tally {u64 tagged=0, invalid=0, absent=0, last=0, exact=0, bad_label=0;};
struct Cell {u32 raw[2]={}, labels[2]={};};
vector<u32> table(CAP,0);
vector<Gene> genes;
vector<uint16_t> owner(1,0);
string cds_reference="N";
array<int,256> code;
u32 findslot(u64 key,const char *q){
    u32 i=(key*0x9e3779b97f4a7c15ull)>>(64-26);
    while(table[i] && memcmp(cds_reference.data()+(table[i]&~AMBIG),q,30)!=0)i=(i+1)&MASK;
    return i;
}
void load(const string &name,bool primary){
    ifstream f(name);
    assert(f);
    int id; string protein,chrom,dna;
    while(f>>id>>protein>>chrom>>dna){
        const u32 offset=cds_reference.size();
        if(primary){
            assert(cds_reference.size()+dna.size()<CAP/2);
            cds_reference.append(dna);
            owner.resize(cds_reference.size(),genes.size());
            genes.push_back({id,offset,(u32)cds_reference.size()});
            assert(genes.size()<65536);
        }
        u64 key=0; int n=0;
        for(u32 j=0;j<dna.size();j++){
            int b=code[dna[j]];
            if(b>3){key=0;n=0;continue;}
            key=((key<<2)|b)&MASK30;
            if(++n<30)continue;
            const u32 x=j-29;
            u32 &slot=table[findslot(key,dna.data()+x)];
            if(slot){
                if(primary || genes[owner[slot&~AMBIG]].id!=id)slot|=AMBIG;
            }else if(primary)slot=offset+x;
        }
    }
}
int main(int argc,char**argv){
    assert(argc==3);
    code.fill(4);code['A']=0;code['C']=1;code['G']=2;code['T']=3;
    string work=argv[1];
    load(work+"/genes.tsv",true);
    cerr<<"Selected "<<genes.size()<<" genes, "<<cds_reference.size()-1<<" bases.\n";
    load(work+"/others.tsv",false);
    vector<bool> mappable(cds_reference.size());
    for(u32 x:table){
        if(!x || x&AMBIG)continue;
        if(x+31>genes[owner[x]].end)continue;
        // t starts at raw offset 27, which is insert position 24.
        if(!memcmp(cds_reference.data()+x+24,"ATCGTA",6)||!memcmp(cds_reference.data()+x+25,"ATCGTA",6))continue;
        mappable[x+12]=true;
    }
    cerr<<"Eligible offsets "<<count(mappable.begin(),mappable.end(),true)<<"\n";
    vector<u32>().swap(table); // Recreate the index for the eligible offsets alone.
    table.assign(CAP,0);
    for(u32 q=12;q<cds_reference.size();q++)if(mappable[q]){
        u32 x=q-12;u64 key=0;
        for(int j=0;j<30;j++)key=(key<<2)|code[cds_reference[x+j]];
        u32 i=findslot(key,cds_reference.data()+x);assert(!table[i]);table[i]=x;
    }
    vector<u64> found; found.reserve(10000000);
    gzFile file=gzopen(argv[2],"rb");assert(file);gzbuffer(file,1<<20);
    char tmp[512],seq[128];
    u64 n=0;
    Tally counts[2];
    while(gzgets(file,tmp,sizeof(tmp))){
        assert(tmp[0]=='@' && gzgets(file,seq,sizeof(seq)));
        assert(gzgets(file,tmp,sizeof(tmp))&&tmp[0]=='+');
        assert(gzgets(file,tmp,sizeof(tmp)));
        assert(strcspn(seq,"\n\r")==52);
        n++;
        const char *match=strstr(seq+27,"ATCGTA");
        if(!match)continue;
        int t=match-seq;
        if(t!=38 && t!=39)continue;
        int len=t-38;
        Tally &c=counts[len];c.tagged++;
        u64 key=0; bool ok=true;
        for(int j=3;j<33;j++){
            int b=code[seq[j]];if(b>3){ok=false;break;}
            key=(key<<2)|b;
        }
        if(!ok||(len&&code[seq[33]]>3)){c.invalid++;continue;}
        u32 slot=table[findslot(key,seq+3)];
        if(!slot){c.absent++;continue;}
        if(len&&cds_reference[slot+30]!=seq[33]){c.last++;continue;}
        c.exact++;
        // The first raw base is discarded. Positions 2-3 and the five
        // immediately before the adapter provide seven putative label bases.
        u32 label=0;
        for(int j=0;j<7;j++){
            int b=code[seq[j<2?j+1:t-7+j]];
            if(b>3){ok=false;break;}
            label=(label<<2)|b;
        }
        if(!ok){label=16384;c.bad_label++;}
        found.push_back((u64(slot+12)<<16)|(len<<15)|label);
    }
    assert(gzeof(file));assert(gzclose(file)==Z_OK);assert(n==31248323);
    cerr<<"Raw "<<n<<" exact "<<found.size()<<"\n";
    ofstream log(work+"/mapping.tsv");
    for(int z=0;z<2;z++){
        const Tally &c=counts[z];
        log<<30+z<<"\t"<<c.tagged<<"\t"<<c.invalid<<"\t"<<c.absent<<"\t"<<c.last<<"\t"<<c.exact<<"\t"<<c.bad_label<<"\n";
    }
    vector<u32>().swap(table);
    sort(found.begin(),found.end());
    ofstream out(work+"/positions.tsv");
    u64 k=0;
    for(Gene g:genes){
        for(u32 q=g.begin;q<g.end;q++){
            if(!mappable[q])continue;
            Cell c;
            while(k<found.size() && (found[k]>>16)==q){
                u64 x=found[k];int len=(x>>15)&1;
                c.raw[len]++;
                if(!(x&(1<<14)) && (!k || x!=found[k-1]))c.labels[len]++;
                k++;
            }
            if(c.raw[0]||c.raw[1])
                out<<g.id<<'\t'<<q-g.begin<<'\t'<<c.raw[0]<<'\t'<<c.raw[1]<<'\t'<<c.labels[0]<<'\t'<<c.labels[1]<<'\n';
        }
    }
    assert(k==found.size());
    ofstream keep(work+"/keep.tsv");
    for(Gene g:genes){
        string s;
        for(u32 q=g.begin;q<g.end;q++)s+=mappable[q]?'1':'0';
        keep<<g.id<<'\t'<<s<<'\n';
    }
}
