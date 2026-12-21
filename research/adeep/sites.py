"""Read selected sites from UCSC 2bit files. All public position fields are one-based inclusive."""
from collections import defaultdict
from pathlib import Path
from struct import unpack
import csv, gzip, hashlib, itertools, re, sys

A = 'MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI'
CODE = dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),
                'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
PACK = [''.join('TCAG'[(j>>i)&3] for i in [6,4,2,0]) for j in range(256)]
def translated(s):
    return ''.join(CODE.get(s[i:i+3],'?') for i in range(0,len(s)-2,3))

def rc(s):
    return s.translate(str.maketrans('AGCT','TCGA'))[::-1]

def read2bit(path, chroms):
    def num(): return unpack('<I',f.read(4))[0]
    with path.open('rb') as f:
        assert num()==0x1a412743 and num()==0
        n=num()
        assert num()==0
        offsets={}
        for i in range(n):
            name=f.read(f.read(1)[0]).decode()
            offsets[name]=num()
        for name in chroms:
            f.seek(offsets[name])
            n=num();k=num()
            starts=[num() for i in range(k)]
            lengths=[num() for i in range(k)]
            f.seek(8*num()+4,1)
            seq=bytearray(''.join(map(PACK.__getitem__,f.read((n+3)//4)))[:n],'ascii')
            for a,b in zip(starts,lengths): seq[a:a+b]=b'N'*b
            yield name,seq

def gtf(path,chroms=None):
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#'): continue
            ch,release,feature,l,h,_,strand,phase,attrs=line.rstrip().split('\t')
            if chroms and ch not in chroms:continue
            gene,tx=attrs.split('"')[1:4:2]
            yield ch,feature,int(l),int(h),strand,gene,tx,phase

def output(path,fields,rows):
    with open(path,'w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields.split()); w.writerows(rows)

def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))

def fasta(path):
    return {r.split()[0]:''.join(r.splitlines()[1:]).upper() for r in path.read_text().split('>')[1:]}

DIRECT=[]

def direct(work,tag,lo,hi,sign,label):
    where=work/(label+'.fa')
    if not where.exists():
        import subprocess, time
        link=('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore'
              f'&id={tag}&seq_start={lo}&seq_stop={hi}&strand={1 if sign=="+" else 2}&rettype=fasta&retmode=text')
        subprocess.run(['curl','-fsSL','--max-time','40','--retry','2',link,'-o',where],check=True)
        time.sleep(.43)
    name,seq=next(iter(fasta(where).items()))
    assert name==tag+':'+(f'{lo}-{hi}' if sign=='+' else f'c{hi}-{lo}')
    DIRECT.append([tag,lo,hi,sign,len(seq),hashlib.sha256(seq.encode()).hexdigest()])
    return seq

def controls(work):
    # Make positive controls from E099, in both orientations.
    import struct,subprocess
    pack=lambda n:struct.pack('<I',n)
    rows=read('../pondfish/fish.csv')
    checks=[]
    for row in rows:
        for d in '+-':
            tag=row['accession'].encode()
            seq='CG'+row['DNA']+'G'
            if d=='-':seq=rc(seq)
            bits=bytes(sum('TCAG'.index(x)<<(6-2*i) for i,x in enumerate(seq[j:j+4])) for j in range(0,len(seq),4))
            header=pack(0x1a412743)+pack(0)+pack(1)+pack(0)+bytes([len(tag)])+tag+pack(21+len(tag))
            tmp=work/'control.2bit'
            tmp.write_bytes(header+pack(len(seq))+pack(0)*3+bits)
            proc=subprocess.run([work/'scan','control',tmp],check=True,capture_output=True,text=True)
            found=[line.split(',') for line in proc.stderr.splitlines() if ',hit,' in line]
            assert len(found)==1
            hit=found[0]
            assert hit[2]==row['AA_matches'] and hit[3]=='1' and hit[7]==d and hit[8]==row['prediction']
            checks.append([tag.decode(),d,hit[2],hit[3],hit[8]])
    output('controls.csv','accession strand identical intact prediction',checks)

def make_tables(work):
    hits=[];dist=[];summ=[]
    for db in ('human','lamp','hag'):
        with (work/f'{db}.best').open() as f:
            hits.extend(r for r in csv.reader(f) if r[1]=='hit')
        with (work/f'{db}.hist').open() as f:dist.extend(csv.reader(f))
        for test in ('continuous','start_stop'):
            counts={int(k):int(n) for x,t,k,n in dist if x==db and t==test}
            summ.append([db,test,sum(counts.values()),max(counts),counts[max(counts)],max(k for k in counts if k<32),
                         sum(n for k,n in counts.items() if k>=32)])
    output('histogram.csv','assembly filter identical windows',dist)
    output('summary.csv','assembly filter windows max_identity at_max next_below32 at_least32',summ)
    output('hits.csv','assembly rule identical intact chrom low126 high126 strand aligned_peptide',hits)

def main(work):
    make_tables(work)
    controls(work)
    hits=read('hits.csv')
    forms=fasta(work/'annot.fa')
    loci=[];nearby=[];markers=[]
    for db in ('lamp','hag'):
        records={r['chrom']:r for r in hits if r['assembly']==db}
        assert len(records)==sum(r['assembly']==db for r in hits)
        chrmap={r.split('\t')[6]:r.split('\t')[2] for r in (work/(db+'.report')).read_text().splitlines()
                if '\tassembled-molecule\t' in r and '\tPrimary Assembly\t' in r}
        regions=[]
        for ch,t,l,h,d,g,tx,ph in gtf(work/(db+'.gtf.gz')):
            if t=='transcript' and g.upper() in ('SLC25A15','DHRSX','ZBED1'):markers.append([db,ch,l,h,d,g,tx])
            if ch in records and t in ('exon','transcript'):
                regions.append((ch,t,l,h,d,g,tx))
        for ch,seq in read2bit(work/(db+'.2bit'),records):
            r=records[ch]
            lo,hi,d=int(r['low126']),int(r['high126']),r['strand']
            fragment=seq[lo-1-200:hi+200].decode()
            if d=='-':fragment=rc(fragment)
            a=fragment[200:329]
            pep=translated(a)
            assert pep[:-1]==r['aligned_peptide'] and pep[-1]=='*'
            assert sum(x==y for x,y in zip(A,pep[:-1]))==int(r['identical'])
            prev=fragment[197:200]
            label={'NC_133684.1':'lamp','NC_133727.1':'lamp2','NC_090433.1':'hag'}[ch]
            left=lo-3*(d=='-')
            right=hi+3*(d=='+')
            assert direct(work,ch,left,right,d,label)==a
            extra=int(a[:3]!='ATG' and prev=='ATG')
            if extra:
                assert direct(work,ch,left,right+3,d,label+'extra')==prev+a
            extent=prev+a if extra else a
            start=200-3*extra
            assert extent[:3]=='ATG' and extent[-3:]=='TGA'
            changes=' '.join(x+str(i)+y for i,(x,y) in enumerate(zip(A,pep),1) if x!=y)
            loci.append([db,chrmap[ch],ch,left,right,d,prev,a[:3],a[-3:],len(extent)//3-1,
                         translated(extent)[:-1],r['identical'],changes,pep[32]+pep[37]+pep[39],
                         fragment[94:97],fragment[start-10:start+7],fragment[start-106:start-103],a])
            for c,t,l,h,ds,g,tx in regions:
                if c!=ch or l>right+100000 or h<left-100000:continue
                overlap=max(0,min(h,right)-max(l,left)+1)
                if t=='exon' and overlap==0: continue
                match=forms.get(tx,'').find(a)+1
                nearby.append([db,ch,t,l,h,ds,g,tx,overlap,match if tx in forms else ''])
    output('sites.csv','assembly chromosome accession low129 high129 strand before codon1 stop length predicted identical changes aligned_33_38_40 at_minus106_aligned start_context at_minus106_start aligned_DNA',loci)
    output('nearby.csv','assembly chrom type start end strand gene transcript overlap_bases exact_129_transcript_position',nearby)
    output('verification.csv','accession low1 high1 strand n oriented_DNA_sha256',DIRECT)
    output('markers.csv','assembly chrom start end strand gene transcript',markers)

if __name__=='__main__':main(Path(sys.argv[1]))
