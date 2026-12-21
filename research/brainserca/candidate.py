"""Post hoc checks of the short TUNAR candidate in the APP control."""
from scan import D,score,variant,screen,read,write,H,W,random,csv,json
from collections import Counter
import sys
tests=[h for f in sorted(D.glob('OVII*.hits.json')) for h in json.load(f.open())['hits'] if h['peptide']=='VITSENDEDR']
example,=[h for h in tests if h['run']=='OVII03997' and h['scan']==3760]
def peaks(h):return sorted([tuple(x) for x in h['peaks']])
def amino(h):return next(a for a,mod in variant(h['peptide']) if mod==h['mod'])
a=amino(example);pp=peaks(example)
series=[]
for i in range(1,len(a)):
 for label,m in [('b'+str(i),sum(a[:i])),('y'+str(len(a)-i),sum(a[i:])+W)]:
  for z in [1,2]:
   pred=m/z+H
   for obs,intensity in pp:
    if abs(obs-pred)<=.30:
     series.append(dict(ion=label,charge=z,expected=round(pred,5),observed=round(obs,5),
                        error=round(obs-pred,5),intensity=round(intensity,2)))
write('ions.csv',series)
sensitivity=[]
for tol in (.05,.10,.15,.20,.30,.50):
 value,n,f,ok,tail=screen(a,example['z'],pp,tol)
 sensitivity.append(dict(tolerance=tol,score=value,breaks=n,intensity_fraction=f,passes=ok,tail=tail))
write('tolerance.csv',sensitivity)
# Compare a peptide with a fixed N-terminal acetyl modification to shuffled sequences.
# Preserve the final R. Move residues, then apply the same N-terminal modification.
# Score the strongest spectrum found for each sequence across the same compatible spectra.
seq='VITSENDEDR'
gen=random.Random(3760)
controls=set()
while len(controls)<499:
 p=''.join(gen.sample(seq[:-1],len(seq)-1))+'R'
 if p!=seq:controls.add(p)
from scan import aa
results=[]
for p in [seq]+sorted(controls):
 masses=[aa[c] for c in p]
 values=[]
 for h in tests:
  x=masses.copy()
  if h['mod']=='N42':x[0]+=42.010565
  val,n,f=score(x,h['z'],peaks(h))
  values.append((val,n>=6 and f>=.15))
 results.append(dict(index=len(results),maximum=max(k for k,ok in values),screen_max=max([k for k,ok in values if ok]+[0])))
for k in ('maximum','screen_max'):
 print(k,results[0][k],sum(x[k]>=results[0][k] for x in results),'of',len(results),'over',len(tests),'candidates')
if len(list(D.glob('OVII*.hits.json')))==60:
 write('shuffle_maxima.csv',results)
# Look for an existing assignment with the same intact mass and charge.
linked=json.load((D/'OVII03997.mapping.json').open())['dat']
for file in D.glob('batch*.csv'):
 for r in csv.DictReader(file.open()):
  if r['file'].split('.')[0]==linked and int(r['charge'])==example['z']:
   assert abs(example['mz']-float(r['mass']))>=.0002,r
print('No matching mass in',linked)
