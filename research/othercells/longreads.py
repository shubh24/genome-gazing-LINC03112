from align import *
rows=list(csv.DictReader(open('linked.csv')))
reads={}
for f in Path('.').glob('SRR146*.hits'):
 d={r['record']:r for r in rows if r['run']==f.stem}
 for n,a,b,s in map(str.split,open(f)):
  if n in d:reads[n]=s if d[n]['direction']=='+' else rc(s)
assert len(reads)==len(rows)
if __name__=='__main__':
 for r in rows:
  n=r['record'];s=reads[n];k=int(r['best_first_acceptor'])-489541
  model=g[3000:3172]+g[k:3895]+g[4078:4350]
  z=align(model,s);first=align(g[2800:3172],s)
  if 'A' not in r['feature_set']:print(n,r['feature_set'],z[:5],first[:5],s[:30],s[-24:])
