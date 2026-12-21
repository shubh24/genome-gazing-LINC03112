"""Compare five animal intervals with the human A and B region."""
import csv, gzip, hashlib, sys
import json, subprocess, pathlib, os, time
root=pathlib.Path(os.environ['WORK'])
def get(name,url):
 p=root/(name+'.json')
 if not p.is_file():
  x=subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','45',url])
  assert 'error' not in json.loads(x)
  p.write_bytes(x)
  time.sleep(.12)
 return json.loads(p.read_text())
def dna(db,ch,start,end):
 return get(db+'_'+ch+'_'+str(start)+'_'+str(end),f'https://api.genome.ucsc.edu/getData/sequence?genome={db};chrom={ch};start={start};end={end}')['dna'].upper()

from itertools import product
import re
code=dict(zip(map(''.join,product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def translate(s):
 return ''.join(code.get(s[i:i+3],'?') for i in range(0,len(s)-2,3))
def rc(s):
 return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
A='MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI*'

def write(name,fields,rows):
 with open(name+'.csv','w',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(fields.split());w.writerows(rows)
intervals=[('danRer11','chr1',32983000,33486000),('danRer11','chr9',54700000,55500000),
           ('danRer11','chr9',55500000,56400000),('rn7','chr20',54419500,54427000),
           ('rn7','chr12',15899000,16304900),('galGal6','chr1',129938000,129943000)]
def getrefs(db):
 p=root/(db+'.ref.gz')
 if not p.is_file():
  subprocess.run(['curl','-fsSL','--retry','2','--max-time','60',f'https://hgdownload.soe.ucsc.edu/goldenPath/{db}/database/ncbiRefSeq.txt.gz','-o',p],check=True)
 with gzip.open(p,'rt') as f:
  return list(csv.reader(f,delimiter='\t'))
def measure(db,ch,x,k,p,orient):
 target=x[k:k+129]
 protein=translate(target)
 prefix=x[k-129:k]
 assert len(prefix)==129 and len(target)==129
 def describe(key):
  chain=translate(x[key:k+129])
  stop=chain.find('*')
  return str(key-k)+':'+(str(key-k+stop*3) if stop!=-1 else 'NA')
 w=[describe(k-129+m.start()) for m in re.finditer('ATG',prefix)]
 assert k>=457
 full=[describe(k-457+m.start()) for m in re.finditer('ATG',x[k-457:k])]
 return [db,ch,p+1,p+129,orient,protein,sum(a==b for a,b in zip(A[:42],protein)),x[k-106:k-103],x[k+113:k+116],len(w),' '.join(w) or 'none',' '.join(full) or 'none',hashlib.sha256(x[k-457:k+129].encode()).hexdigest()]
def scan(seq,st,db,ch):
 for strand,x in [('+',seq),('-',rc(seq))]:
  for j in re.finditer('ATG',x):
   k=j.start()
   if x[k+126:k+129] not in ('TGA','TAG','TAA'): continue
   protein=translate(x[k:k+129])
   if sum(a!=b for a,b in zip(A,protein))<=10:
    pos=st+(k if strand=='+' else len(seq)-k-129)
    yield measure(db,ch,x,k,pos,strand)
def run():
 sys.path.insert(0,'../../rna-pairs')
 import fields
 human=rc(fields.sub(2584026,2584611))
 assert translate(human[457:])==A
 rows=[measure('hg38','chrX',human,457,2584025,'-')]
 meta=[]
 for db,ch,start,end in [*intervals,('OZ077248.1','chr7',489540,497540)]:
  s=dna(db,ch,start,end) if db!='OZ077248.1' else pathlib.Path('../mouse/window.txt').read_text().strip()
  assert len(s)==end-start
  matches=list(scan(s,start,db,ch));rows+=matches
  meta.append([db,ch,start,end,len(matches),hashlib.sha256(s.encode()).hexdigest()])
 write('intervals','assembly chr start0 end hits dna_sha256',meta)
 write('sequences','assembly chr first last strand prediction matching_residues triplet_minus106 triplet_plus113 upstream_ATGs start_and_stop_offsets starts_in_457 context_sha256',rows)
 assert len(rows)==6
 counts=[];hashes=[]
 fish=[]
 for db,ch,x,y in intervals:
  if db!='danRer11':continue
  for r in rows:
   if r[:2]==[db,ch] and x<=r[2]-1<y:
    i=r[2]-1-x
    fish.append(dna(db,ch,x,y)[i:i+129])
 assert len(fish)==2
 words=[]
 for n in [15,21,30]:
  s,u=fish
  words.append([n,len(s)-n+1,sum(s[i:i+n] in u or s[i:i+n] in rc(u) for i in range(len(s)-n+1))])
 write('fish_words','length windows matches_between_copies',words)
 for db in ('danRer11','rn7','galGal6'):
  ref=getrefs(db)
  hashes.append([db,hashlib.sha256((root/(db+'.ref.gz')).read_bytes()).hexdigest()])
  for genome,ch,start,end,strand,*_ in rows:
   if genome!=db: continue
   assert strand=='+'
   for r in ref:
    if r[2]!=ch or r[3]!='+':continue
    exons=list(zip(map(int,r[9].strip(',').split(',')),map(int,r[10].strip(',').split(','))))
    before=int(r[4])-start+1
    spans=[max(0,min(y,end)-max(x,start-1)) for x,y in exons]
    if not sum(spans) and r[12].lower()!='dhrsx':continue
    counts.append([db,ch,r[12],r[1],int(r[4])+1,before,len(exons),exons[0][1],spans[0],sum(spans)])
 write('models','assembly chr symbol accession first_base offset_from_A exons end_first_exon first_exon_overlap total_overlap',sorted(counts))
 write('refsha','assembly gz_sha256',hashes)
if __name__=='__main__':run()
