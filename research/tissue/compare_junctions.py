import csv,collections,statistics as st
def read(p):return csv.DictReader(open(p),delimiter='\t',quoting=csv.QUOTE_NONE)
joins={int(r['end']):{k:int(n) for k,n in (v.split(':') for v in r['samples'].split(',') if v)} for r in read('nearby.tsv') if r['start']=='2567293' and r['strand']=='-'}
keys=[2583843,2609105,2570010,2604999]
assert joins[keys[0]]=={k:int(n) for k,n in (v.split(':') for v in next(read('junction.tsv'))['samples'].split(',') if v)}
samples=list(read('samples.tsv'))
with open('junction_comparison.csv','w') as out:
 w=csv.writer(out); w.writerow(['min_rin','tissue','donors','marker','cortex_median','tissue_median','cortex_higher','ties','tissue_higher'])
 for rin in (0,7):
  data=collections.defaultdict(lambda:collections.defaultdict(list))
  for r in samples:
   d,t,k,n=r['SUBJID'],r['SMTSD'],r['rail_id'],float(r['SMRDTTL'] or 0)
   if not d or not t or n<=0 or float(r['SMRIN'] or 0)<rin:continue
   total=sum(j.get(k,0) for j in joins.values())
   data[t][d].append([joins[z].get(k,0)*1e8/n for z in keys]+[total*1e8/n,joins[keys[0]].get(k,0)/total if total>=5 else None])
  for t in sorted(data):
   cortex=data['Brain - Cortex']
   for i,label in enumerate(keys+['all','fraction_5plus']):
    vals=[]
    for d in data[t].keys() & cortex.keys():
     v=[[s[i] for s in a[d] if s[i]!=None] for a in [cortex,data[t]]]
     if all(v):vals.append(tuple(map(st.median,v)))
    if not vals:continue
    w.writerow([rin,t,len(vals),label,*[round(st.median(a),4) for a in zip(*vals)],sum(a>b for a,b in vals),sum(a==b for a,b in vals),sum(a<b for a,b in vals)])
