from longreads import *
with open('upstream.csv','w') as o:
 w=csv.writer(o);w.writerow('run record flags downstream_read_start upstream_query_start upstream_query_end upstream_genomic_start upstream_genomic_end identity first_join_end acceptor score gain_vs_original'.split())
 for r in rows:
  n=r['record'];s=reads[n]
  z=align(g[3772:3895]+g[4078:4350],s)
  before=s[:z[3]]
  # Search for a continuous segment ahead of the downstream exon.
  a=align(g[:3772],before)
  options=[]
  for q in [3772,3776]:
   for p in range(3150,3340):
    if g[p:p+2]=='GT':options.append((align(g[3000:p]+g[q:3895]+g[4078:4350],s)[0],p,q))
  best,p,q=max(options)
  w.writerow([r['run'],n,r['feature_set'],z[3],a[3],a[4],a[1]+489541,a[2]+489540,a[7],p+489540,q+489541,best,best-int(r['chain_score'])])
