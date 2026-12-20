"""Scan two chicken regions. Pass a cache directory containing linc-* inputs if available."""
from pathlib import Path
import subprocess,sys,tempfile,csv,json,gzip,itertools,hashlib
temp=tempfile.TemporaryDirectory()
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(temp.name)
sources=[]
def get(name,url):
    p=base/('linc-'+name)
    if not p.exists():
        subprocess.run(['curl','-fsSL','--retry','2',url,'-o',str(p)],check=True)
    return p
def dna(name,g,c,a,b):
    url=f'https://api.genome.ucsc.edu/getData/sequence?genome={g};chrom={c};start={a};end={b}'
    x=json.load(open(get(name+'.json',url)))
    assert (x['genome'],x['chrom'],x['start'],x['end'])==(g,c,a,b)
    s=x['dna'].upper()
    assert len(s)==b-a
    sources.append((url,hashlib.sha256(s.encode()).hexdigest()))
    return s
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
code=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def protein(s):return ''.join(code[s[i:i+3]] for i in range(0,len(s),3))
ref=protein(rc(json.load(open('../../human.json'))['dna'].upper()))
url='https://hgdownload.soe.ucsc.edu/goldenPath/galGal6/database/ncbiRefSeq.txt.gz'
p=get('chick-ref.gz',url)
sources.append((url,hashlib.sha256(p.read_bytes()).hexdigest()))
gene,=[l.split('\t') for l in gzip.open(p,'rt') if '\tXM_015277734.2\t' in l]
assert gene[2:5]==['chr1','+','129980979'] and gene[12]=='DHRSX'
url='https://hgdownload.soe.ucsc.edu/goldenPath/galGal4/liftOver/galGal4ToGalGal6.over.chain.gz'
p=get('chick.chain.gz',url)
sources.append((url,hashlib.sha256(p.read_bytes()).hexdigest()))
checks=set()
for line in gzip.open(p,'rt'):
    a=line.split()
    if not a:continue
    if a[0]=='chain':
        h=a;x,y=int(h[5]),int(h[10]);continue
    n=int(a[0])
    if h[4]==h[9]=='+' and h[2]==h[7]:
        if h[2]=='chr26' and x<=3567265 and x+n>=3567386:
            checks.add((h[2],3567265+y-x))
        if h[2]=='chr1' and y<=129940511 and y+n>=129940640:
            checks.add((h[2],129940511+x-y))
    if len(a)==3:x+=n+int(a[1]);y+=n+int(a[2])
assert checks=={('chr26',3626001),('chr1',127994913)}
assert dna('original','galGal4','chr1',127994913,127995042)=='N'*129
with open('summary.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('name assembly chromosome start0 end exact_count exact_positions_0based exact_sequence'.split())
    for name,g,c,a,b in [('dhrsx','galGal6','chr1',129580979,130018568),('chick','galGal6','chr26',3570000,3680000),('pigeon','colLiv1','KB375380',4185473,4185900),('fly','ficAlb2','chr1',37119364,37119897)]:
        s=dna(name,g,c,a,b)
        hits=[]
        for strand,t in [('+',s),('-',rc(s))]:
            for i in range(len(s)-128):
                if t[i:i+3]!='ATG' or t[i+126:i+129] not in ('TAA','TAG','TGA'):continue
                part=t[i:i+129]
                if set(part)<=set('ACGT') and protein(part)==ref:
                    hits.append((strand+str(a+i if strand=='+' else b-i-129),part))
        w.writerow([name,g,c,a,b,len(hits),' '.join(x for x,y in hits),' '.join(y for x,y in hits)])
with open('sources.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['url','sha256']);w.writerows(sources)
