import csv,statistics as st,collections
def read(f):
 return csv.DictReader(open(f),delimiter='\t',quoting=csv.QUOTE_NONE)
j,=read('junction.tsv')
assert (j['chromosome'],j['start'],j['end'],j['strand'])==('chrX','2567293','2583843','-')
hits={k:int(v) for k,v in [s.split(':') for s in j['samples'].split(',') if s]}
assert len(hits)==int(j['samples_count']) and sum(hits.values())==int(j['coverage_sum'])
allrows=list(read('samples.tsv'))
assert len(set(x['rail_id'] for x in allrows))==len(allrows)
assert not set(hits)-set(x['rail_id'] for x in allrows)
for minrin in [0,7]:
 dat=collections.defaultdict(lambda:collections.defaultdict(list))
 for x in allrows:
  if not (x['SUBJID'] and x['SMTSD'] and float(x['SMRDTTL'] or 0)>0 and float(x['SMRIN'] or 0)>=minrin):continue
  dat[x['SMTSD']][x['SUBJID']].append(1e8*hits.get(x['rail_id'],0)/float(x['SMRDTTL']))
 med={t:{d:st.median(v) for d,v in y.items()} for t,y in dat.items()}
 c=med['Brain - Cortex']
 with open(f'paired_rin{minrin}.csv','w') as h:
  w=csv.writer(h);w.writerow(['tissue','donors','detected','median_per100M','same_donors','cortex_higher','equal','cortex_lower','paired_median_difference'])
  for t,m in sorted(med.items(),key=lambda x:-st.median(x[1].values())):
   diff=[c[d]-m[d] for d in c.keys()&m.keys()]
   w.writerow([t,len(m),sum(v>0 for v in m.values()),round(st.median(m.values()),3),len(diff),sum(x>0 for x in diff),diff.count(0),sum(x<0 for x in diff),round(st.median(diff),3) if diff else ''])
