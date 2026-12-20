from compare import groups,meta
from collections import defaultdict
from statistics import mean
import csv
with open('neural.csv','w') as f:
 w=csv.writer(f); w.writerow(['day','runs','marker_per100M','total_per100M','others_per100M','min_marker','max_marker','marker_share','mean_sample_share'])
 for day in (0,1,2,4,5,11,18):
  rows=groups['SRP041159','Day '+str(day)]
  rate=lambda col:[1e8*int(r[col])/int(r['n']) for r in rows]
  m=rate('marker');a=rate('sum')
  w.writerow([day,len(m),*[round(z,4) for z in [mean(m),mean(a),mean(a)-mean(m),min(m),max(m),sum(int(r['marker']) for r in rows)/sum(int(r['sum']) for r in rows),mean(x/y for x,y in zip(m,a))]]])
lines=defaultdict(lambda:defaultdict(list))
for (study,t),rows in groups.items():
 if study=='SRP094424':
  for r in rows: lines[t][meta(r,'cell line')].append(r)
def value(t,k):
 rows=lines[t][k]; m,a,n=[sum(int(r[x]) for r in rows) for x in ('marker','sum','n')]
 return [m,a,n,1e8*m/n,1e8*a/n]
with open('matched.csv','w') as f:
 w=csv.writer(f); w.writerow(['target','line']+[a+'_'+b for a in ['iPSC','target'] for b in ['marker','total','spots','marker_rate','total_rate']])
 for t in ['Hepatocyte-Like Cell','White Adipocyte']:
  ks=sorted(lines[t].keys() & lines['iPSC'].keys()); print(t,len(ks))
  pairs=[(value('iPSC',k),value(t,k)) for k in ks]
  for k,(x,y) in zip(ks,pairs):w.writerow([t,k,*x,*y])
  for i in (3,4):print(i,sum(x[i]>y[i] for x,y in pairs),sum(x[i]==y[i] for x,y in pairs),sum(x[i]<y[i] for x,y in pairs),mean(x[i] for x,y in pairs),mean(y[i] for x,y in pairs))
  print('both informative',sum(x[1]>0 and y[1]>0 for x,y in pairs),'both >=5',sum(x[1]>=5 and y[1]>=5 for x,y in pairs))
  for a in zip(*pairs): print(sum(x[0] for x in a),sum(x[1] for x in a))
