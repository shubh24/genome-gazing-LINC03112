"""Check 28-base fragments on human autosomes outside chromosome 19."""
import csv,gzip,struct,sys,hashlib
from pathlib import Path
from collections import Counter,defaultdict
from bisect import bisect_right

def write(name,cols,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(cols.split())
        w.writerows(rows)

def genomic(path):
    """Read bases directly from a little-endian UCSC 2bit file."""
    f=path.open('rb')
    def u():return struct.unpack('<I',f.read(4))[0]
    assert u()==0x1a412743 and u()==0
    n=u()
    assert u()==0
    chrom={}
    for _ in range(n):
        name=f.read(f.read(1)[0]).decode()
        chrom[name]=u()
    cache={}
    table=[''.join('TCAG'[(v>>i)&3] for i in (6,4,2,0)) for v in range(256)]
    def seq(name,i,j):
        if name not in cache:
            f.seek(chrom[name])
            size=u()
            k=u(); starts=[u() for _ in range(k)]; ends=[x+u() for x in starts]
            f.seek(u()*8+4,1)
            cache[name]=f.tell(),size,starts,ends
        pos,size,starts,ends=cache[name]
        assert 0<=i<j<=size
        k=bisect_right(ends,i)
        if k<len(starts) and starts[k]<j:return 'N'*(j-i)
        f.seek(pos+i//4)
        return ''.join(map(table.__getitem__,f.read((j+3)//4-i//4)))[i%4:i%4+j-i]
    return seq

def genes(genome,annotation,chrom19):
    auto={'chr19'} if chrom19 else {'chr'+str(i) for i in range(1,23) if i!=19}
    all_genes={}
    for line in gzip.open(annotation,'rt'):
        r=line.split('\t')
        if r[2] not in auto or not r[1].startswith('NM_') or r[13:15]!=['cmpl','cmpl']:continue
        a,b=map(int,r[6:8])
        ex=list(zip(*[map(int,x.strip(',').split(',')) for x in r[9:11]]))
        l=sum(max(0,min(j,a)-i) for i,j in ex)
        h=sum(max(0,j-max(i,b)) for i,j in ex)
        n=sum(j-i for i,j in ex)-l-h
        if r[3]=='-':l,h=h,l
        if l<30 or h<30 or n<303 or n%3:continue
        if n<=all_genes.get(r[12],(0,))[0]:continue
        all_genes[r[12]]=n,l,h,r[2],r[3],ex
    for g,(n,l,h,chrom,strand,ex) in all_genes.items():
        seq=''.join(genome(chrom,i,j) for i,j in ex)
        if strand=='-':seq=seq.translate(str.maketrans('ACTG','TGAC'))[::-1]
        if 'N' in seq or seq[l:l+3]!='ATG' or seq[-h-3:-h] not in {'TAA','TAG','TGA'}:continue
        yield g,n-3,seq[l-30:len(seq)-h+30]

def survey(genome,annotation,seen,chrom19,width):
    evidence=defaultdict(set)
    for insert,umis in seen.items():
        evidence[insert[:width]].update((insert,umi) for umi in umis)
    mapping={}
    for n,(gene,stop,seq) in enumerate(genes(genomic(genome),annotation,chrom19),1):
        for j in range(len(seq)-27):
            k=seq[j:j+width]
            if k in evidence:
                mapping[k]=None if k in mapping else (j-30,j-30-stop)
    starts=Counter();ends=Counter();phase=Counter(); sites=Counter()
    for k,v in mapping.items():
        if v is None:continue
        s,d=v
        c=len(evidence[k])
        if 40<=s and d<=-50:
            phase[s%3]+=c
            sites[s%3]+=1
        if -30<=s<30:starts[s]+=c
        if -30<=d<30:ends[d]+=c
    group='chr19' if chrom19 else 'other_autosomes'
    profile=[[group,width,j,starts[j],ends[j]]for j in range(-30,30)]
    counts=['SRR5680918',625507,group,width,n,len(seen),sum(v is not None for v in mapping.values()),sum(v is None for v in mapping.values()),*[p[i] for p in (phase,sites) for i in range(3)]]
    print(group,width,n,phase,sites)
    return profile,counts

def original(genome,annotation,raw):
    """Recreate the E010 21-base control exactly and compare distinct sites."""
    dna=genomic(genome)
    records={}
    for line in gzip.open(annotation,'rt'):
        f=line.split()
        if f[2]!='chr19' or not f[1].startswith('NM_') or f[13:15]!=['cmpl','cmpl']:continue
        a,b=map(int,f[6:8])
        ex=list(zip(*[map(int,x.strip(',').split(',')) for x in f[9:11]]))
        s=''.join(dna('chr19',max(i,a),min(j,b)) for i,j in ex if i<b and j>a)
        if f[3]=='-':s=s.translate(str.maketrans('ACGT','TGCA'))[::-1]
        if s.startswith('ATG') and len(s)%3==0 and s[-3:] in ['TAA','TAG','TGA'] and len(s)>len(records.get(f[12],'')):
            records[f[12]]=s
    idx={}
    for gene,s in records.items():
        for j in range(45,len(s)-66):
            k=s[j:j+21]
            if k in raw:idx[k]=(j%3,gene,j,s[j:j+28]) if k not in idx else None
    assert len(records)==1390
    rows=[]
    for k,item in idx.items():
        if item is None:continue
        frame,gene,j,ref=item
        markers={r[31:36] for r in raw[k]}
        full={r[31:36] for r in raw[k] if ref==r[3:31]}
        rows.append([gene,j,frame,len(raw[k]),len(markers),len(full)])
    write('influence','gene cds_position phase different_reads markers full_markers',sorted(rows))

def control(prefix,genome,annotation):
    raw=defaultdict(set)
    seen=defaultdict(set)
    with gzip.open(prefix,'rt') as inp:
        for _ in range(625507):
            assert next(inp).startswith('@SRR5680918.')
            seq=next(inp).strip();next(inp);next(inp)
            assert len(seq)==51
            if seq.find('CGTAAAGAT',24)==36:raw[seq[3:24]].add(seq)
            if seq[36:45]=='CGTAAAGAT' and 'N' not in seq[3:36]:
                seen[seq[3:31]].add(seq[31:36])
    original(genome,annotation,raw)
    prof=[];phase=[]
    for chrom19,width in [(False,28),(False,21),(True,28)]:
        a,b=survey(genome,annotation,seen,chrom19,width)
        prof.extend(a);phase.append(b)
    write('known','group anchor relative_left start stop',prof)
    write('phase','run prefix_records group anchor genes unique_inserts unique_in_genes ambiguous p0 p1 p2 collapsed0 collapsed1 collapsed2',phase)
    write('controls_sha','file sha256',[[x.name,hashlib.file_digest(x.open('rb'),'sha256').hexdigest()] for x in [prefix,genome,annotation]])

if __name__=='__main__':control(*map(Path,sys.argv[1:]))
