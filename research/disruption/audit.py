"""Check the saved projections. Optional --refresh verifies the coordinate chain and downloads records."""
from pathlib import Path
import csv,gzip,itertools,json,subprocess,sys,tempfile
def save(name,header,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)
def rc(s):
    return s.upper().translate(str.maketrans('ACGT','TGCA'))[::-1]
code=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def protein(s):
    return ''.join(code[s[i:i+3]] for i in range(0,len(s)-2,3))
human=rc(json.load(open('../../human.json'))['dna'])
blocks=[]
for b in Path('../../blocks.maf').read_text().split('a score=')[1:6]:
    rows=[l.split() for l in b.splitlines() if l.startswith('s ')]
    blocks.append({r[1].split('.')[0]:r for r in rows})
out=[]
for k in sorted(set.union(*map(set,blocks))-{'hg38'}):
    parts=[b[k] for b in blocks if k in b]
    if len(parts)<5:
        out.append([k,'missing','','','']);continue
    if any(a[1]!=b[1] or a[4]!=b[4] or int(a[2])+int(a[3])!=int(b[2]) for a,b in zip(parts,parts[1:])):
        out.append([k,'discontinuous','','','']);continue
    h=''.join(b['hg38'][-1] for b in blocks)
    positions=[i for i,c in enumerate(h) if c!='-']
    region=slice(positions[0],positions[128]+1)
    s=''.join(r[-1] for r in parts)[region]
    assert rc(h[region].replace('-',''))==human
    status='gap' if any((x=='-')!=(y=='-') for x,y in zip(s,h[region])) else 'aligned'
    seq=rc(s.replace('-',''))
    if k=='taeGut2':
        assert parts[0][1:3]==['taeGut2.chr1','35184420'] and parts[0][4]=='+'
        old=seq
    out.append([k,status,len(seq),seq,protein(seq)])
save('animals','assembly status bases projection translation_from_first_base',out)
print(len(old),protein(old),protein(old).index('*'))
def fetch(url,target):
    subprocess.run(['curl','-fsSL','--retry','2',url,'-o',str(target)],check=True)
def clinical(f):
    losses=[r for r in json.load(open(f))['clinvarCnv'] if r['type'] in ('Deletion','copy number loss')]
    save('losses','accession start1 end1 length type',sorted([[r['name'],r['chromStart']+1,r['chromEnd'],r['chromEnd']-r['chromStart'],r['type']] for r in losses],key=lambda r:r[3]))
def verify(path):
    mapping={}
    on=False
    for l in gzip.open(path,'rt'):
        a=l.split()
        if not a:on=False;continue
        if a[0]=='chain':
            on=a[-1]=='3'
            if on:
                assert a[2]=='chr1' and a[7]=='chr2' and a[9]=='-'
                p,q,n=int(a[5]),int(a[10]),int(a[8])
            continue
        if not on:continue
        size=int(a[0])
        for i in range(max(p,35184420),min(p+size,35184550)):
            mapping[i]=n-1-q-(i-p)
        if len(a)>1:p+=size+int(a[1]);q+=size+int(a[2])
    assert set(mapping.values())==set(range(80526763,80526892))
    assert set(range(35184420,35184550))-mapping.keys()=={35184510}
if '--refresh' in sys.argv:
    with tempfile.TemporaryDirectory() as t:
        path=Path(t)/'chain.gz'
        fetch('https://hgdownload.soe.ucsc.edu/goldenPath/taeGut2/liftOver/taeGut2ToGCA_009819655.1.over.chain.gz',path)
        verify(path)
        fetch('https://api.genome.ucsc.edu/getData/sequence?genome=GCA_009819655.1;chrom=chr2;start=80526763;end=80526892','finch.json')
        f=Path(t)/'clinvar.json'
        fetch('https://api.genome.ucsc.edu/getData/track?genome=hg38;track=clinvarCnv;chrom=chrX;start=2584025;end=2584154',f)
        clinical(f)
new=json.load(open('finch.json'))['dna'].upper()
print('Old',protein(old),'New',protein(new),'Human',protein(human))
print('Differences after deletion',sum(a!=b for a,b in zip(old[:39]+old[40:],new)))
assert len(new)==129 and protein(new)==protein(human)
losses=list(csv.DictReader(open('losses.csv')))
assert all(int(r['start1'])<=2584026 and int(r['end1'])>=2584154 for r in losses)
print(len(losses),'loss records. Smallest',losses[0])
