"""Check each passing spectrum against a limited human sequence library."""
from collections import defaultdict
import re,sys,gzip,hashlib,json
from pathlib import Path
from scan import aa,H,W,score,write,D
ref=Path(sys.argv[2])
assert hashlib.sha256(ref.read_bytes()).hexdigest()=='4d15a4f2c5ed0eba1fa20b82ed4dcbcb7891510ff22bb874cbf51204311e1ece'
tests=[]
queries=defaultdict(list)
for file in sorted(D.glob('OVII*.hits.json')):
 for h in json.load(file.open())['hits']:
  if h['group'] not in ('LINC03112','TUNAR','SERCA2'):continue
  for method,threshold in [('primary',25),('alternate',10)]:
   pre='' if method=='primary' else 'alternate_'
   if not h[pre+'passes'] or h[pre+'tail']>.01:continue
   test=len(tests)
   tests.append((h,method,pre))
   for isotope in range(3):
    target=(h['mz']-H)*h['z']-isotope*1.003355
    margin=h['mz']*h['z']*threshold*1e-6
    for b in range(int(target-margin),int(target+margin)+1):queries[b].append((test,target,margin))
competitors=defaultdict(dict)
def search(seq,m,changes):
 for test,target,margin in queries.get(int(m),()):
  if abs(target-m)>margin:continue
  h,method,pre=tests[test]
  if seq.replace('I','L')==h['peptide'].replace('I','L'):continue
  key=(seq,changes)
  if key in competitors[test]:continue
  a=[aa[c] for c in seq]
  for j,mod in changes:a[j]+=mod
  v=score(a,h['z'],[tuple(x) for x in h['peaks']],.30 if method=='primary' else .5)[0]
  competitors[test][key]=v
if tests:
 data=gzip.open(ref,'rt').read().split('>sp|')[1:]
 assert len(data)==42545
 for entry in data:
  protein=''.join(entry.splitlines()[1:])
  pieces=re.split('(?<=[RK])(?!P)',protein)
  for start in range(len(pieces)):
   seq=''
   for piece in pieces[start:start+3]:
    if not piece:continue
    seq+=piece
    if len(seq)<6:continue
    if len(seq)>32 or not set(seq)<=aa.keys():break
    base=W+sum(aa[c] for c in seq)
    for cam in (False,True) if 'C' in seq else (False,):
     cmods=tuple((j,57.021464) for j,c in enumerate(seq) if c=='C') if cam else ()
     m=base+len(cmods)*57.021464
     search(seq,m,cmods)
     if 'M' in seq and int(m+15.994915) in queries:
      for j,c in enumerate(seq):
       if c=='M':search(seq,m+15.994915,cmods+((j,15.994915),))
results=[]
for i,(h,method,pre) in enumerate(tests):
 options=competitors[i]
 best=max(options.values(),default=0)
 results.append(dict(run=h['run'],scan=h['scan'],group=h['group'],peptide=h['peptide'],method=method,
                     score=h[pre+'score'],competing_forms=len(options),best_score=best,above_all=h[pre+'score']>best))
print('competition',len(results),'tests',sum(r['above_all'] for r in results),'above all')
if len(list(D.glob('OVII*.hits.json')))==60:write('competition.csv',results)
else:print(results[:3])
