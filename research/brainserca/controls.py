"""Repeat the fragment tolerance check on the passing pump candidates."""
from scan import D,write,read,json,screen,variant
rows=[]
for r in read('competition.csv'):
 if r['method']!='primary' or r['above_all']!='True':continue
 data=json.load((D/(r['run']+'.hits.json')).open())
 h,=[h for h in data['hits'] if h['peptide']==r['peptide'] and str(h['scan'])==r['scan'] and h['passes']]
 peaks=[tuple(a) for a in h['peaks']]
 a=next(m for m,mod in variant(h['peptide']) if mod==h['mod'])
 for tol in (.10,.15,.20,.30,.50):
  score,n,f,passed,tail=screen(a,h['z'],peaks,tol)
  rows.append(dict(run=r['run'],scan=r['scan'],bait=data['bait'],group=r['group'],peptide=r['peptide'],tol=tol,
                   score=score,cuts=n,fraction=f,screen=passed,tail=tail,pass_all=passed and tail<=.01))
write('control_tolerance.csv',rows)
for t in (.1,.15,.2,.3,.5):
 v=[r for r in rows if r['tol']==t and r['group']=='SERCA2']
 print(t,sum(r['pass_all'] for r in v),'of',len(v))
