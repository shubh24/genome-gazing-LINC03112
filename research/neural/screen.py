import csv,re,collections,os,sys
sys.path.insert(0,'../othercells')
from process import joins,total,keys,read
assert os.stat('../othercells/samples.tsv').st_size==1123798771
states=collections.defaultdict(lambda:collections.Counter())
titles={}
with open('screen.tsv','w') as o:
 w=csv.writer(o,delimiter='\t')
 w.writerow('study run marker all alt intermediate title attrs'.split())
 for r in read('../othercells/samples.tsv'):
  proj=r['study'];k=r['rail_id'];n=total[k];m=joins[2583843].get(k,0)
  attrs=r['sample_attributes'];tit=r['sample_title'] or r['experiment_title'];s=tit+' '+attrs
  t=r['study_title'];titles[proj]=t
  a=states[proj]
  a['n']+=1;a['sig']+=n>=5;a['marker']+=m
  for key,pat in [('neural',r'neuro|neura|cortical|motor neuron|\bMN\b|\bNPC\b'),('early',r'ips[ _-]?c|pluripotent|hesc|stem cell')]:
   if re.search(pat,s,re.I):a[key]+=1
  if n or re.search('neu|pluripot|differentiation',t,re.I):w.writerow([proj,r['external_id'],m,n,joins[2609105].get(k,0),joins[2570010].get(k,0),tit,attrs[:550]])
with open('ranked.tsv','w') as o:
 for p,a in sorted(states.items(),key=lambda pair:-pair[1]['sig']):
  if a['sig']>=2 and a['neural'] and a['early'] and a['marker']>0:
   print(p,a['n'],a['sig'],a['early'],a['neural'],a['marker'],titles[p],sep='\t',file=o)
