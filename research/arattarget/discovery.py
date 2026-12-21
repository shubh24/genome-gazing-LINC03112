"""Optional lead search in existing reference files. Does not filter any rat call."""
from pathlib import Path
from hashlib import file_digest
import mmap, struct, sys
from analyze import save

def scan(path,query):
    with path.open('rb') as fh, mmap.mmap(fh.fileno(),0,access=mmap.ACCESS_READ) as f:
        def num(i):return struct.unpack_from('<I',f,i)[0]
        assert num(0)==0x1A412743
        chrom={}
        p=16
        for _ in range(num(8)):
            k=f[p]
            ch=f[p+1:p+1+k].decode()
            p+=1+k
            a=num(p)
            p+=4
            if a>=len(f):continue
            n=num(a)
            b=a+8+8*num(a+4)
            start=b+8+8*num(b)
            chrom[ch]=(start,n)
        for strand,dna in [('+',query),('-',query.translate(str.maketrans('ACGT','TGCA'))[::-1])]:
            for pad in range(4):
                fragment=dna[pad:][:((len(dna)-pad)//4)*4]
                word=bytes(sum('TCAG'.index(fragment[i+j])<<(6-2*j) for j in range(4))
                           for i in range(0,len(fragment),4))
                a=0
                while (b:=f.find(word,a))>=0:
                    a=b+1
                    local=''.join('TCAG'[(y>>shift)&3] for y in f[b-2:b+len(word)+2]
                                  for shift in (6,4,2,0))
                    if local[8-pad:8-pad+len(dna)]!=dna:continue
                    for ch,(start,n) in chrom.items():
                        x=(b-start)*4-pad
                        if 0<=x<=n-len(dna):yield ch,x+1,x+len(dna),strand

if __name__=='__main__':
    # The query is 21 shared letters at the Nnat reference locus.
    query='ATCGGCTGGTACATCTTCCGC'
    out=[]
    for arg in sys.argv[1:]:
        path=Path(arg)
        with path.open('rb') as f:h=file_digest(f,'sha256').hexdigest()
        hits=list(scan(path,query))
        for hit in hits or [['','','','']]:
            out.append([path.name,h,len(hits),*hit])
    save('discovery','reference sha256 count chrom first last strand',out)
