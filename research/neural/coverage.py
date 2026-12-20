from pathlib import Path
import csv,json,collections,statistics as st
regions=dict(recipe=(2584025,2584154),shared=(2566028,2567292),shared600=(2566692,2567292),adjacent=(2583856,2584025),alternate=(2609105,2609183),intron=(2583504,2583633),upstream=(2584700,2584829))
import sys
sys.path.insert(0,'../public_methods')
from donor_audit import workbook
qc={x['B']:{'corrected_donor':x['K'].split('_')[0], 'stage':x['E']} for x in workbook('../othercells/labels.xlsx') if not x['I']}
assert len(qc)==76
rows=[r for r in csv.DictReader(open('screen.tsv'),delimiter='\t') if r['study'] in ['SRP056822','SRP124299','SRP041179','SRP047194','SRP126560','SRP094424','SRP041159']]
clones=collections.defaultdict(set)
for r in rows:
 if r['study']=='SRP056822':
  d=dict(x.split(';;',1) for x in r['attrs'].split('|') if ';;' in x)
  r.update(group=d['group'],donor=d['patient id'],clone=d['iPSc clone'],stage=r['title'].split('_')[0])
  clones[r['clone']].add(r['stage'])
D=collections.defaultdict(collections.Counter)
miss=[]
with open('coverage_runs.csv','w') as o:
 w=csv.writer(o);w.writerow(['study','run','unit','stage','total',*regions])
 for r in rows:
  s,id,t=r['study'],r['run'],r['title']
  if s=='SRP056822':
   if len(clones[r['clone']])!=3 or t.endswith('Replicate2'):continue
   d,k=r['donor'],r['stage']
  elif s=='SRP124299':
   if t not in qc:continue
   q=qc[t];d,k=q['corrected_donor'],'NPC' if q['stage']=='NPC' else 'Neuron'
  elif s=='SRP126560' and '-control-' in t:d,k='control',t.split('-')[1]
  elif s=='SRP041179' and t.startswith('Day '):d,k='H9',t.split()[1]
  elif s in ['SRP041159','SRP094424']:
   attr=dict(x.split(';;',1) for x in r['attrs'].split('|') if ';;' in x)
   d=attr['cell line'];k=attr['time'] if s=='SRP041159' else attr['cell type']
  elif s=='SRP047194':
   attr=dict(x.split(';;',1) for x in r['attrs'].split('|') if ';;' in x)
   d=attr['donor id'];k=next(v for key,v in attr.items() if key.startswith('number of days'))
  else:continue
  p=Path('coverage',id+'.json')
  if not p.exists() or not p.stat().st_size:miss.append(id);continue
  data=json.load(open(p));counts={'total':data['total']}
  for label,(u,v) in regions.items():
   counts[label]=sum(max(0,min(v,b)-max(u,a))*c for ch in ['chrX','chrY'] for a,b,c in data[ch])
  w.writerow([s,id,d,k,*counts.values()])
  D[s,d,k].update(counts)
assert not miss, miss
with open('coverage_units.csv','w') as o:
 w=csv.writer(o);w.writerow(['study','unit','stage',*regions,'ratio','ratio_600'])
 for (s,d,k),c in sorted(D.items()):
  for label,(u,v) in regions.items():c[label]=1e9*c[label]/(v-u)/c['total']
  c['ratio']=c['recipe']/c['shared'] if c['shared'] else None
  c['ratio_600']=c['recipe']/c['shared600'] if c['shared600'] else None
  w.writerow([s,d,k,*[round(c[z],5) if c[z]!=None else '' for z in [*regions,'ratio','ratio_600']]])
with open('coverage_comparison.csv','w') as o:
 w=csv.writer(o);w.writerow(['study','start','end','metric','groups','increased','ties','median_start','median_end'])
 for s,t,end in [('SRP056822','iPSC','Neuron'),('SRP056822','NPC','Neuron'),('SRP124299','NPC','Neuron'),('SRP047194','0','31'),('SRP126560','iPSC','Neuron'),('SRP041159','Day 0','Day 18'),('SRP094424','iPSC','Hepatocyte-Like Cell'),('SRP094424','iPSC','White Adipocyte')]:
  for measure in [*regions,'ratio','ratio_600']:
   a=[(x[measure],D[s,d,end][measure]) for (p,d,k),x in D.items() if p==s and k==t and (s,d,end) in D]
   a=[z for z in a if None not in z]
   if a:
    row=[s,t,end,measure,len(a),sum(y>x for x,y in a),sum(y==x for x,y in a),*[round(st.median(z),4) for z in zip(*a)]]
    w.writerow(row)
    if measure in ['recipe','shared','ratio']: print(*row)
