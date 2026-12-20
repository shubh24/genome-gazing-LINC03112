import gzip, struct,subprocess as sp, csv,hashlib,tempfile,sys,json
from pathlib import Path
from sources import urls
tmp=tempfile.TemporaryDirectory()
prefix=str(Path(sys.argv[1])/'both') if len(sys.argv)>1 else tmp.name+'/both'
manifest=[]
def get(name,url,span=None):
 p=Path(prefix+name)
 if not p.exists():
  sp.run(['curl','-fsSL','--max-time','90','--retry','2','--max-filesize','18000000']+(['-r',span] if span else [])+[url,'-o',str(p)],check=True)
 manifest.append([url,span,hashlib.sha256(p.read_bytes()).hexdigest()])
 return p
def index(p):
 with gzip.open(p) as f:
  assert f.read(4)==b'TBI\1'
  read=lambda fmt:struct.unpack('<'+fmt,f.read(struct.calcsize('<'+fmt)))
  n,*_,l=read('8i')
  chroms=f.read(l).rstrip(b'\0').split(b'\0')
  for ch in chroms:
   for _ in range(read('i')[0]):
    b,k=read('Ii')
    f.read(16*k)
   a=read(str(read('i')[0])+'Q')
   if ch in [b'X',b'chrX']:return a
def fetch(k):
 url=urls[k]
 a=index(get(k+'.tbi',url+'.tbi'))
 pos=2502067 if k in ['gn2','phase3'] else 2584026
 i=(pos-1)>>14
 lo=a[i]>>16
 hi=(a[i+1]>>16)+131071

 if k=='phase3':lo,hi=22565902,22807353
 if k=='NYGC':lo,hi=53386115,53758787
 path=get(k+('2.bin' if k in ['NYGC','phase3'] else '.bin'),url,f'{lo}-{hi}')
 assert path.stat().st_size==hi-lo+1
 with gzip.open(path,'rt') as f:
  next(f)
  seen=False;before=False
  for line in f:
   c,p,rs,r,alt,q,flag,info,*calls=line.strip().split('\t')
   p=int(p)
   if p<pos:before=True;left=p
   if p>=pos+129:
    seen=True
    brackets.append([k,left,p,len(calls)-1 if calls else '',sum('|' in x.split(':')[0] for x in calls[1:]) if calls else ''])
    break
   if p+len(r)<=pos:continue
   data=dict(x.split('=',1) for x in info.split(';') if '=' in x)
   if calls:
    genotypes=[x.split(':')[0] for x in calls[1:]]
    assert all(x in ['0|0','0|1','1|0','1|1'] for x in genotypes)
    ac=sum(x.count('1') for x in genotypes)
    an=2*len(genotypes)
    hom=genotypes.count('1|1')
   else:ac,an,hom=data['AC'],data['AN'],data['nhomalt']
   results.append([k,p-pos+2584026,r,alt,flag,ac,an,hom])
  assert seen and before
def save(name,header,rows):
 with open(name+'.csv','w',newline='') as f:
  w=csv.writer(f,lineterminator='\n'); w.writerow(header.split());w.writerows(rows)
results=[];brackets=[]
if __name__=='__main__':
 hg=json.loads(get('hg19.json','https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chrX;start=2502066;end=2502195').read_text())
 assert hg['dna']==json.load(open('../../human.json'))['dna']
 frequencies=[]
 for row in csv.DictReader(open('../natural/variants.csv')):
  if row['effect'] not in ['early_stop','start_change','stop_loss'] and row['B_change']!='Q45*':continue
  rs=row['id'][2:]
  data=json.loads(get(('db' if rs=='1313712262' else rs)+'.json','https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/'+rs).read_text())
  for a in data['primary_snapshot_data']['allele_annotations']:
   for b in a['frequency']:
    if b['observation']['inserted_sequence']==row['alt']:
     frequencies.append([row['id'],row['alt'],b['study_name'],b['allele_count'],b['total_count']])
 save('frequency','id alt source AC AN',frequencies)
 for k in urls:fetch(k)
 save('brackets','source preceding following flanking_samples phased_diploid',brackets)
 save('genotypes','source position38 ref alt filter AC AN homozygotes',results)
 save('manifest','url bytes sha256',manifest)
