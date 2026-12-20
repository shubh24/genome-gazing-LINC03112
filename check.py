"""Offline audit of public reference alignments. Run with Python 3."""
import json,itertools,statistics,math,csv
from pathlib import Path
root=Path(__file__).resolve().parent
def read(name):return json.loads((root/name).read_text())
def rc(x):return x.translate(str.maketrans('ACTG','TGAC'))[::-1]
code=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def aa(x):return ''.join(code[x[i:i+3]] for i in range(0,len(x)-2,3))
ref=rc(read('human.json')['dna'].upper())
assert len(ref)==129 and aa(ref)[0]=='M' and aa(ref).index('*')==42
print('Human',aa(ref))
blocks=[]
for b in (root/'blocks.maf').read_text().split('a score=')[1:6]:
 rows=[l.split() for l in b.splitlines() if l.startswith('s ')]
 assert all(len(x[-1])==len(rows[0][-1]) and int(x[3])==len(x[-1].replace('-','')) for x in rows)
 d={x[1].split('.')[0]:x for x in rows}
 assert len(d)==len(rows)
 blocks.append(d)
allids=set.union(*map(set,blocks))
common=set.intersection(*map(set,blocks))
print('UCSC represented',len(allids),'all five blocks',len(common))
def project(s,h,start):
 p=[i for i,c in enumerate(h) if c!='-'][start:start+129]
 return s[p[0]:p[-1]+1].upper()
h=''.join(b['hg38'][-1] for b in blocks)
h0=h
assert rc(project(h,h,0).replace('-',''))==ref
rows=[]
def score(src,name,s,t):
 if any(a!=b and '-' in (a,b) for a,b in zip(s,t)) or set(s)-set('ACGT-'):
  rows.append([src,name,'gap or ambiguous']);return
 s=s.replace('-','')
 assert len(s)==129
 changes=[sum(a!=b for a,b in zip(ref[i:126:3],s[i:126:3])) for i in range(3)]
 diff=sum(a!=b for a,b in zip(aa(ref)[:42],aa(s)[:42]))
 syn=sum(s[i:i+3]!=ref[i:i+3] and aa(s[i:i+3])==aa(ref[i:i+3]) for i in range(0,126,3))
 rows.append([src,name,'intact' if aa(s)[0]=='M' and aa(s).find('*')==42 else 'start/stop differs',*changes,syn,diff])
for k in sorted(allids):
 if k not in common:rows.append(['UCSC',k,'missing block']);continue
 x=[b[k] for b in blocks]
 if any(a[1]!=b[1] or a[4]!=b[4] or int(a[2])+int(a[3])!=int(b[2]) for a,b in zip(x,x[1:])):
  rows.append(['UCSC',k,'discontinuous']);continue
 score('UCSC',k,rc(project(''.join(a[-1] for a in x),h,0)),rc(project(h,h,0)))
for file in ['alignment.json','extended.json']:
 a=read(file)[0]['alignments']
 h=a[0]['seq']
 start=129 if file=='extended.json' else 0
 t=project(h,h,start)
 assert t.replace('-','')==ref
 for x in a:
  if x['seq_region'].startswith('Ancestor'):continue
  score(file,x['species']+'_'+x['seq_region'],project(x['seq'],h,start),t)
with (root/'comparisons.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['source','assembly_or_species','status','base1_changes','base2_changes','base3_changes','silent_codons','aa_differences'])
 for r in rows:w.writerow(r+['']*(8-len(r)))
for r in rows:
 if len(r)==8:print(*r)
p={i['start']:i['value'] for i in read('phylo.json')['phyloP100way']}
for label,start in [('upstream',2584282),('recipe',2584153),('downstream',2584024)]:
 print(label,[round(statistics.mean(p[start-j] for j in range(i,126,3)),3) for i in range(3)])
def tail(n,k):return sum(math.comb(n,i) for i in range(k,n+1))/2**n
print('Human two-frame one-sided tail',tail(99,47))
# Compare the three ways to group bases, using only changes at shared positions 3..122 (zero-based).
# Ignore stop-to-stop matches as evidence of a preserved amino acid.
for frame in range(3):
 silent=total=0
 seen={}
 for r in rows:
  if r[0]!='UCSC' or r[2]!='intact' or r[1]=='hg38':continue
  s=rc(project(''.join(b[r[1]][-1] for b in blocks),h0,0).replace('-',''))
  for i in range(3,123):
   if s[i]==ref[i]:continue
   j=i-(i-frame)%3
   a,b=aa(ref[j:j+3]),aa(s[j:j+3])
   total+=1
   silent+=a==b and a!='*'
   seen[(i,s[i],s[j:j+3])]=a==b and a!="*"
  if r[1]=='danRer10' and frame==0:
   print('Zebrafish mismatches',[(j+1,a,b) for j,(a,b) in enumerate(zip(aa(ref),aa(s))) if a!=b])
 print("Distinct site, base and codon contexts",sum(seen.values()),"of",len(seen))
 print('Offset',frame,'changes in codons preserving amino acid',silent,'of',total)
