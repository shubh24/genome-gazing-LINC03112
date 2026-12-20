import csv,collections,statistics as st
m=collections.defaultdict(collections.Counter)
for r in csv.DictReader(open('coverage_runs.csv')):
 if r['study']!='SRP094424':continue
 d=r['unit'][:-1];assert d.isnumeric()
 m[d,r['stage']].update({k:float(r[k]) for k in ['recipe','shared','total']})
assert len(m)==102
with open('metabolic.csv','w') as f:
 w=csv.writer(f);w.writerow(['target','region','pairs','up','same','down','median_before','median_after'])
 for k in ['Hepatocyte-Like Cell','White Adipocyte']:
  for r,n in [('recipe',129),('shared',1264)]:
   q=[tuple(m[d,t][r]/m[d,t]['total']*1e9/n for t in ['iPSC',k]) for d in sorted({d for d,t in m})]
   row=[k,r,len(q),sum(b>a for a,b in q),sum(a==b for a,b in q),sum(b<a for a,b in q),*[round(st.median(x),3) for x in zip(*q)]]
   w.writerow(row);print(row)
