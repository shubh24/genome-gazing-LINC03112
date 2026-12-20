from fields import *
import collections,csv,sys
db={r['run_accession']:r for r in csv.DictReader(open('../aws-runs/expected.tsv'),delimiter='\t')}
rows=[]
for i in (15,16,19,20,23,24):
 r='SRR56809'+str(i)
 b='SRR56809'+str(i-2)
 f=Path(r+'.measured.json')
 if not f.exists(): continue
 a=json.loads(f.read_text())
 assert a['reads']==int(db[r]['read_count'])
 samples=Path('../aws-runs')/(b+'-results')
 if i==15:samples=Path('../stem')
 if i==23:samples=Path('../neuron')
 data=dict(RNA=r,Ribo=b,stage=a['sample'],RNA_reads=a['reads'])
 for label,path in [('RNA',Path(r+'.hits')),('Ribo',samples/'candidates.tsv')]:
  if not path.exists() or (label=='Ribo' and i not in (15,23) and not (samples/'verified.json').exists()):continue
  total=int(db[r if label=='RNA' else b]['read_count'])
  lines=[line.split()[2] for line in path.read_text().splitlines()]
  for k in (21,30):
   seqs=[s for s in lines if any(w in rc(target) for w in windows(s,k))]
   opposite=[s for s in lines if any(w in target for w in windows(s,k))]
   data[label+str(k)+'_other_strand']=len(opposite)
   if label=='RNA':assert len(seqs)+len(opposite)==a['recipe'+str(k)]
   for mode,objects in [('raw',seqs),('distinct',set(seqs))]:
    key=label+str(k)+'_'+mode
    data[key]=len(objects)
    data[key+'_per100m']=len(objects)*1e8/total
  if label=='Ribo':data['Ribo_reads']=total
 for e in ends:data['join_'+str(e)]=a[str(e)]
 for mode in ['raw','distinct']:
  key='21_'+mode+'_per100m'
  if data['RNA'+key] and 'Ribo'+key in data:data['relative_occupancy_'+mode]=data['Ribo'+key]/data['RNA'+key]
 rows.append(data)
 print(r, a['sample'], 'RNA21/raw,distinct,opposite,30',data['RNA21_raw'],data['RNA21_distinct'],data['RNA21_other_strand'],data['RNA30_raw'],'junctions',[a[str(e)] for e in ends], 'RNA/RP per100M,ratio',*(round(data.get(x,0),3) for x in ('RNA21_raw_per100m','Ribo21_raw_per100m','relative_occupancy_raw','relative_occupancy_distinct')))
if rows:
 with open('pairs.csv','w') as out:
  w=csv.DictWriter(out,fieldnames=list(dict.fromkeys(k for row in rows for k in row)));w.writeheader();w.writerows(rows)
