// E105-style search of the same hare reference, independent of exact DNA tiles.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>
#include <zlib.h>
using namespace std;
const string A="MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI";
const string CODE="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
array<int,256> num;
void examine(const string& name, const string& dna){
    const int n=dna.size();
    uint64_t eligible=0, with_ends=0;
    int best=-1;
    for (int offset=0;offset<3;offset++) {
        int m=(n-offset)/3;
        if (m<42) continue;
        string plus(m,'?'),minus(m,'?');
        for (int k=0,j=offset; k<m; k++, j+=3){
            int a=num[dna[j]], b=num[dna[j+1]], c=num[dna[j+2]];
            if((a|b|c)>=4) continue;
            plus[k]=CODE[a*16+b*4+c];
            minus[m-k-1]=CODE[(c*16+b*4+a)^42];
        }
        for(int strand=0;strand<2;strand++){
            const string& s=strand?minus:plus;
            int last=-1;
            for (int i=0;i<m;i++){
                if(s[i]=='*'||s[i]=='?'){last=i;continue;}
                if(i-last<42) continue;
                eligible++;
                const int j=i-41;
                bool complete=s[j]=='M' && i+1<m && s[i+1]=='*';
                with_ends+=complete;
                auto p=s.data()+j;uint8_t same=0;
                for(int k=0;k<42;k++) same+=p[k]==A[k];
                best=max(best,(int)same);
                if (same>=32){
                    int left=offset+3*(strand ? m-1-i : j)+1;
                    cout<<"H\t"<<name<<'\t'<<left<<'\t'<<left+125<<'\t'<<(strand?"-":"+")
                        <<'\t'<<(int)same<<'\t'<<complete<<'\t'<<s.substr(j,42)<<'\n';
                }
            }
        }
    }
    cout<<"S\t"<<name<<'\t'<<n<<'\t'<<eligible<<'\t'<<with_ends<<'\t'<<best<<'\n';
}
int main(int argc,char **argv){
    assert(argc==2);
    num.fill(4);num['T']=0;num['C']=1;num['A']=2;num['G']=3;
    gzFile file=gzopen(argv[1],"rb");
    assert(file);gzbuffer(file,1<<20);
    string tag,seq;
    static char buf[1<<16];
    while(gzgets(file,buf,sizeof(buf))){
        if(buf[0]=='>'){
            if(!tag.empty())examine(tag,seq);
            tag=string(buf+1,strcspn(buf+1," \t\r\n"));seq.clear();
        }else{
            for(char *c=buf;*c!='\0';c++)if(*c!='\n'&&*c!='\r')seq.push_back(*c & ~32);
        }
    }
    assert(gzeof(file)&&!tag.empty());examine(tag,seq);
    assert(gzclose(file)==Z_OK);
}
