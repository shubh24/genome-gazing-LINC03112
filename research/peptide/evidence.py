import csv,gzip,re,json,hashlib,sys,itertools
from pathlib import Path
r=next(r for r in csv.DictReader(open('../evolution/frames.csv')) if r['assembly']=='hg38')
code=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
A=''.join(code[r['A_DNA'][i:i+3]] for i in range(0,126,3))
B=r['predicted_if_ATG_and_stop']
assert len(A)==42 and len(B)==73
def norm(x):return x.replace('I','L')
def fasta(f):
 name=None;s=[]
 for line in f:
  if line[0]=='>':
   if name:yield name,''.join(s)
   name=line.split()[0][1:];s=[]
  else:s.append(line.strip())
 if name:yield name,''.join(s)
def check(p,k):
 meta=next(x for x in json.load(open('zen.json'))['files'] if x['key'].startswith(k))
 assert Path(p).stat().st_size==meta['size']
 assert 'md5:'+hashlib.file_digest(open(p,'rb'),'md5').hexdigest()==meta['checksum']
def digest(x):return [s for s in re.split('(?<=[KR])(?!P)',x) if s]
if 'gtex' in sys.argv:
 check('gtex.gz','GTEx_StringTie_proteins_dedup.fa.gz')
 count=0
 motifs={x:[f for f in digest(x) if len(f)>=8] for x in [A,B]}
 with open('coverage.tsv','w') as out:
  for n,s in fasta(gzip.open('gtex.gz','rt')):
   count+=1
   for label,x in [('A',A),('B',B)]:
    if any(f in s for f in motifs[x]):print(label,n,x in s,','.join(f for f in digest(x) if len(f)>=8 and f in s),sep='\t',file=out)
 print('GTEx proteins',count);sys.exit()
P=[norm(s) for n,s in fasta(gzip.open('human.fasta.gz','rt'))]
print('reviewed human sequences',len(P))
for label,x in [('A',A),('B',B)]:
 for f in digest(x):
  print(label,f,len(f),sum(norm(f) in s for s in P))
for k in ['S4','S5']:
 check(k+'.gz','Table_'+k+'_')
 f=gzip.open(k+'.gz','rt');next(f);N=M=0;minl=999
 for l in f:
  row=l.rstrip().split('\t');s=row[0 if k=='S4' else 8];N+=1;minl=min(minl,len(s))
  for label,x in [('A',A),('B',B)]:
   if k=='S4':hit=norm(s) in norm(x)
   else:hit=norm(x) in norm(s)
   if hit: print(k,label,'match',s,row[1:4]);M+=1
 print(k,N,'rows',M,'matches. shortest',minl)
check('multi.gz','20220127peptides_more')
f=gzip.open('multi.gz','rt');next(f)
seqs={l.split('\t')[0] for l in f}
orig=gzip.open('S4.gz','rt');next(orig)
others={l.split('\t')[0] for l in orig}
print('multi',len(seqs),'combined',len(seqs | others),'hits',[x for x in seqs if norm(x) in norm(A) or norm(x) in norm(B)])
for tag in ['other','multiple.EachLoc']:
 check(tag+'.gz','20231210NW_pep.pepquery.'+tag)
 f=gzip.open(tag+'.gz','rt');next(f)
 sx={l.split('\t')[0] for l in f}
 print(tag,len(sx))
 others.update(sx)
print('total',len(others),'hits',[x for x in others if norm(x) in norm(A) or norm(x) in norm(B)])
precursor=next(s.rstrip('*') for n,s in fasta(gzip.open('gtex.gz','rt')) if n=='ALL_29834935.p2')
assert precursor.endswith(A)
print('extra residues',len(precursor)-len(A),'precursor digest',digest(precursor))
print('extended molecule hits',[x for x in others if norm(x) in norm(precursor)])
