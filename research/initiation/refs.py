"""Prepare reference windows from the same UCSC sources as the previous frame analysis."""
import sys, gzip, hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'rna-pairs'))
from fields import rc,sub,target
root=Path(sys.argv[1])
chromfile,genesfile=map(Path,sys.argv[2:4])
for p in chromfile,genesfile:
    print(p.name,hashlib.sha256(p.read_bytes()).hexdigest())
chrom=''.join(gzip.open(chromfile,'rt').read().splitlines()[1:]).upper()
assert len(chrom)==58617616
genes={}
for line in gzip.open(genesfile,'rt'):
    f=line.split()
    if f[2]!='chr19' or not f[1].startswith('NM_') or f[13:15]!=['cmpl','cmpl']:continue
    a,b=map(int,f[6:8])
    ex=list(zip(*[map(int,x.strip(',').split(',')) for x in f[9:11]]))
    s=''.join(chrom[i:j] for i,j in ex)
    before=sum(max(0,min(j,a)-i) for i,j in ex)
    after=sum(max(0,j-max(i,b)) for i,j in ex)
    if f[3]=='-':
        s=rc(s)
        before,after=after,before
    cds=s[before:len(s)-after]
    if before<42 or len(cds)<225:continue
    if cds.startswith('ATG') and len(cds)%3==0 and cds[-3:] in ['TAA','TAG','TGA'] and len(cds)>genes.get(f[12],(0,))[0]:
        genes[f[12]]=len(cds),s[before-42:before+225]
ref=rc(sub(2583844,2584611))
assert ref[457:457+129]==rc(target) and all(ref[457+i:457+i+3]=='ATG' for i in [-339,-106,0])
with (root/'refs.tsv').open('w') as f:
    print('LINC03112',457,ref,sep='\t',file=f)
    for gene,(n,s) in sorted(genes.items()):
        print(gene,42,s,sep='\t',file=f)
print(len(genes),'control genes')
