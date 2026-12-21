"""Construct the natural RNA models and controls using published exon coordinates."""
from pathlib import Path
import sys, re, hashlib, csv, gzip, subprocess
from collections import defaultdict
from itertools import product
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'aend'))
from control import genomic, write
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'rna-pairs'))
from fields import rc, sub

code=dict(zip(map(''.join,product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def translated(s):
    return ''.join(code[s[i:i+3]] for i in range(0,len(s)-2,3))
def digest(s):
    return hashlib.sha256(s.encode()).hexdigest()
def table(path):
    with open(path+'.csv') as f:return list(csv.DictReader(f))
def models(g,org):
    spans=defaultdict(list)
    for p in [Path('../longreads/locus.gtf'),org]:
        for row in p.read_text().splitlines():
            chrom,source,feature,a,b,_,d,_,attr=row.split('\t')
            if d=='-' and feature=='exon':
                name=re.search('transcript_id "([^"]+)"',attr)[1]
                spans[name].append((chrom,int(a),int(b)))
    expected={r['model']:int(r['bases_before_A']) for r in table('../synthesis/starts') if r['start_offset_from_A']=='0'}
    assert len(expected)==3
    for name,z in expected.items():
        exons=sorted(spans[name],reverse=True)
        assert len(exons)==2
        (chrom,lo,hi),(c,u,v)=exons
        assert chrom==c and lo==2583844 and v==2567292 and hi-2584154==z
        first=rc(g(chrom,lo-1,hi))
        second=rc(g(chrom,u-1,v))
        s=first[z:]+second
        assert first[z:]==rc(sub(lo,2584154))
        assert len(first[z:])==311
        stop=next(k for k in range(129,len(s)-2,3) if code[s[k:k+3]]=='*')
        starts=[]
        for j in range(129,stop):
            if s[j:j+3]=='ATG':
                end=next((k for k in range(j,len(s)-2,3) if code[s[k:k+3]]=='*'),None)
                starts.append((j,j%3,end,(end-j)//3 if end else ''))
        assert s[126:129]=='TGA' and '*' not in translated(s[:126])
        yield [name,chrom,lo,hi,u,v,z,len(s)+z,s[126:133],stop,s[stop:stop+3],stop//3,stop//3-42,digest(s)],s,starts

def controls(g,ref):
    names='DIO1 DIO2 DIO3 GPX1 GPX2 GPX3 GPX4 GPX6 MSRB1 SEPHS2 TXNRD1 TXNRD2 TXNRD3 SELENOF SELENOH SELENOI SELENOK SELENOM SELENON SELENOO SELENOP SELENOS SELENOT SELENOV SELENOW'.split()
    candidates=defaultdict(list)
    with gzip.open(ref,'rt') as f:
        for line in f:
            r=line.split()
            if r[12] not in names or not re.fullmatch('chr([0-9]+|X|Y)',r[2]):continue
            if not r[1].startswith('NM_') or r[13:15]!=['cmpl','cmpl']:continue
            a,b=map(int,r[6:8])
            ex=list(zip(*[map(int,x.strip(',').split(',')) for x in r[9:11]]))
            s=''.join(g(r[2],i,j)for i,j in ex)
            l=sum(max(0,min(j,a)-i) for i,j in ex)
            h=sum(max(0,j-max(i,b)) for i,j in ex)
            if r[3]=='-':s=rc(s);l,h=h,l
            cds=s[l:len(s)-h];tail=s[len(s)-h:]
            if len(cds)%3 or not cds.startswith('ATG') or not tail or 'N' in s:continue
            if cds[-3:] not in ['TGA','TAG','TAA']:continue
            ugas=sum(cds[i:i+3]=='TGA' for i in range(0,len(cds)-3,3))
            if ugas:candidates[r[12]].append((len(tail),r[1],ugas,tail))
    for gene in names:
        if gene not in candidates:
            yield gene,'',0,''
        else:
            n,label,ugas,tail=max(candidates[gene])
            yield gene,label,ugas,tail

def run(d,genome,org,ref,cmsearch):
    g=genomic(genome)
    samples=list(models(g,org))
    write('models','name chrom first_lo first_hi last_lo last_hi A_offset transcript_length stop_context next_stop triplet potential_length additional after_Astart_sha256',[a for a,b,c in samples])
    write('starts','model offset phase next_stop length',[[a[0],*row]for a,b,c in samples for row in c])
    seqs=[(a[0],a[0],0,s[129:]) for a,s,c in samples]+list(controls(g,ref))
    with open(d/'tails.fa','w') as f:
        for gene,label,k,tail in seqs:
            if tail:print('>'+gene,tail,sep='\n',file=f)
    cms=[d/f'secis{i}.cm' for i in range(1,6)]
    (d/'models.cm').write_bytes(b''.join(p.read_bytes() for p in cms))
    scores={}
    for p in cms:
        tags={line.split()[0]:line.split()[1] for line in p.read_text().splitlines() if line.startswith(('NAME ','GA '))}
        scores[tags['NAME']]=float(tags['GA'])
    subprocess.run([str(cmsearch),'--max','--cpu','2','--toponly','-T','0','--tblout',str(d/'out.tbl'),str(d/'models.cm'),str(d/'tails.fa')],stdout=subprocess.DEVNULL,check=True)
    hits=defaultdict(list)
    for line in (d/'out.tbl').read_text().splitlines():
        if line.startswith('#'):continue
        r=line.split()
        bits=float(r[14]);cut=scores[r[2]]
        hits[r[0]].append((r[2],bits,cut,int(bits>=cut),int(r[7]),int(r[8])))
    write('scores','target model bits threshold passed start end',[[name,*h] for name in sorted(hits) for h in hits[name]])
    write('secis','gene accession inner_TGA bases sha256 max_bits passing_hits',[[gene,label,k,len(seq),digest(seq),max((h[1] for h in hits[gene]),default=''),sum(h[3] for h in hits[gene])]for gene,label,k,seq in seqs])
    write('inputs','name sha256',[[p.name,hashlib.file_digest(p.open('rb'),'sha256').hexdigest()] for p in [genome,org,ref]+cms])
    print('with known controls',len(seqs)-3,'passing',sum(any(h[3] for h in hits[g]) for g,t,k,s in seqs[3:]))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
