import json,itertools,collections,csv
from pathlib import Path
code=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def aa(x):return ''.join(code.get(x[i:i+3],'?') for i in range(0,len(x)-2,3))
def rc(s):return s.upper().translate(str.maketrans('ACGT','TGCA'))[::-1]
ref=rc(json.load(open('../../human.json'))['dna'])
def readmaf(file,n):
 blocks=[]
 for block in Path(file).read_text().split('a score=')[1:]:
  rows=[l.split() for l in block.splitlines() if l.startswith('s ')]
  assert rows[0][1]=='hg38.chrX' and int(rows[0][2])==2584025+sum(int(b['hg38'][3]) for b in blocks)
  d={r[1].split('.')[0]:r for r in rows}
  assert len(d)==len(rows)
  blocks.append(d)
  if int(rows[0][2])+int(rows[0][3])>=2584025+n:break
 h=rc(''.join(b['hg38'][-1] for b in blocks))
 for k in sorted(set.union(*map(set,blocks))):
  x=[b[k] for b in blocks if k in b]
  if any(a[1]!=b[1] or a[4]!=b[4] or int(a[2])+int(a[3])!=int(b[2]) for a,b in zip(x,x[1:])) or k not in blocks[0] or k not in blocks[-1]:continue
  s=rc(''.join(b[k][-1] if k in b else '-'*len(b['hg38'][-1]) for b in blocks))
  yield k,h,s,len(h.replace('-',''))-129
def extract(k,h,s,a):
 p=[i for i,c in enumerate(h) if c!='-']
 assert h.replace('-','')[a:a+129]==ref
 A=s[p[a]:p[a+128]+1].replace('-','')
 intact=len(A)==129 and set(A)<=set('ACGT') and aa(A)[0]=='M' and aa(A).find('*')==42
 if not intact:return
 upstream=s[p[a-106]:p[a]].replace('-','')
 t=s[p[a-106]:p[a-104]+1].replace('-','')
 if len(t)!=3 or set(upstream)-set('ACGT'):return
 d=len(upstream)
 length=aa(upstream+A).find('*')
 B=(length*3-d if t=='ATG' and length>=0 else '')
 return [k,sum(x!=y for x,y in zip(aa(A),aa(ref))),t,d,(-d)%3,B,aa(upstream+A)[:length] if B!='' else '',A]
rows=[]
for src,gen in [('UCSC',readmaf('region.maf',246)),('Ensembl',[(r['species'],a[0]['seq'].upper(),r['seq'].upper(),129) for a in [json.load(open('../../extended.json'))[0]['alignments']] for r in a if r['seq_region']!='Y'])]:
 for args in gen:
  v=extract(*args)
  if v:rows.append([src]+v);print(src,*v[:6])
with open('frames.csv','w') as f:
 w=csv.writer(f);w.writerow(['dataset','assembly','A_aa_differences','aligned_start','distance_to_A','phase_if_used','first_stop_relative_to_A_if_ATG','predicted_if_ATG_and_stop','A_DNA']);w.writerows(rows)
# Check the subset with a continuous, ungapped alignment of A only.
from collections import Counter
counts=Counter()
with open('A_control.csv','w') as f:
 w=csv.writer(f);w.writerow(['assembly','A_differences','A_codon38','overlapping_triplet','silent_in_A_changed_in_plus2','silent_in_A_unchanged_in_plus2'])
 for k,h,s,a in readmaf('region.maf',129):
  p=[i for i,c in enumerate(h) if c!='-']
  sl=slice(p[a],p[a+128]+1)
  if any((x=='-')!=(y=='-') for x,y in zip(h[sl],s[sl])):continue
  t=s[sl].replace('-','')
  if set(t)-set('ACGT') or aa(t)[0]!='M' or aa(t).find('*')!=42:continue
  z=Counter()
  for i in range(2,113,3):
   if t[i]==ref[i] or t[i-2:i]!=ref[i-2:i] or t[i+1:i+3]!=ref[i+1:i+3]:continue
   if aa(t[i-2:i+1])==aa(ref[i-2:i+1]):z[aa(t[i:i+3])==aa(ref[i:i+3])]+=1
  w.writerow([k,sum(x!=y for x,y in zip(aa(t),aa(ref))),t[111:114],t[113:116],z[False],z[True]])
  counts[t[113:116]]+=1
print(counts)
