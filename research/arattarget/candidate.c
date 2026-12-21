/* Secondary screening before the masked codon test.
 * Include every 21+ base overlap with a possible changed codon and at most
 * one other changed letter. One of four consecutive 5-base words must match.
 * The final alignment and the per-codon tests run in Python. */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <assert.h>
#include <zlib.h>
static int key(const char *s){
    int k=0;
    for(int j=0;j<5;j++) k=4*k+((s[j]>>1)&3);
    return k;
}
int main(int argc,char **argv){
    assert(argc==2 && strlen(argv[1])==249);
    const char *ref=argv[1]+60;
    /* Indices relative to the start of A. */
    int starts[1024][249], count[1024]={0};
    for(int j=-50;j<=129;j++){
        int k=key(ref+j);
        starts[k][count[k]++]=j;
    }
    char h[512],s[512],q[512];long n=0, valid=0, potential=0;
    gzFile file=gzdopen(0,"rb");gzbuffer(file,1048576);
    while(gzgets(file,h,512)){
        assert(h[0]=='@' && gzgets(file,s,512) && gzgets(file,h,512)
            && h[0]=='+' && gzgets(file,q,512));
        n++;
        int len=strcspn(s,"\n\r");
        assert(len==52 && strcspn(q,"\n\r")==len);
        s[len]=q[len]='\0';
        char *tag=strstr(s+27,"ATCGTA");
        if(!tag)continue;
        int L=(tag-s)-8;
        if(L<21 || strspn(s+3,"ACGT")<L)continue;
        valid++;
        int emit=0;
        for(int shift=0;shift<20 && !emit;shift+=5){
            int k=key(s+3+shift);
            for(int t=0;t<count[k];t++){
                int pos=starts[k][t]-shift;
                if(pos+L<21 || pos>108)continue;
                const char *target=ref+pos;
                int diff=0;
                for(int j=0;j<L;j++)if(s[3+j]!=target[j] && ++diff>4)break;
                if(diff<=4){emit=1;break;}
            }
        }
        if(emit){printf("%ld %s %s\n",n,s,q);potential++;}
    }
    assert(gzeof(file));assert(gzclose(file)==Z_OK);
    fprintf(stderr,"%ld %ld %ld\n",n,valid,potential);
    return 0;
}
