"""Run from research/context after preparing local source tables."""
import csv,collections,statistics as st,gzip
from pathlib import Path
def read(p):
 return csv.DictReader(open(p),delimiter='\t',quoting=csv.QUOTE_NONE)
j,=read('../tissue/junction.tsv')
counts={k:int(n) for k,n in (v.split(':') for v in j['samples'].split(',') if v)}
brain=collections.defaultdict(lambda:collections.defaultdict(lambda:[0,0]))
for r in read('../tissue/samples.tsv'):
 if r['SMTSD'] not in ['Brain - Cortex','Brain - Hippocampus','Brain - Cerebellum','Brain - Frontal Cortex (BA9)'] or not r['SMRDTTL'] or not r['AGE']:continue
 age='20-49' if r['AGE']<'50' else r['AGE']
 x=brain[r['SMTSD'],age][r['SUBJID']]
 x[0]+=counts.get(r['rail_id'],0);x[1]+=float(r['SMRDTTL'])
with open('age.csv','w') as out:
 w=csv.writer(out);w.writerow(['region','age','donors','detected','median_per100M'])
 for (region,age),ds in sorted(brain.items()):
  x=[1e8*m/n for m,n in ds.values() if n]
  w.writerow([region,age,len(x),sum(i>0 for i in x),round(st.median(x),2)])
names={r['run_accession']:r for r in read('../../aws-runs/expected.tsv')}
sra={r['run']:r for r in read('../neural/screen.tsv') if r['study']=='SRP109126'}
groups=collections.defaultdict(list)
with open('fractions.csv','w') as out:
 w=csv.writer(out);w.writerow(['run','sample','marker','all_joins','spots','per100M_spots'])
 for run,r in sorted(names.items()):
  if run not in sra:continue
  n=int(r['read_count']);m=int(sra[run]['marker']);rate=m*1e8/n
  groups[r['sample_title'].rsplit('_rep',1)[0]].append(rate)
  w.writerow([run,r['sample_title'],m,sra[run]['all'],n,round(rate,3)])
for k,x in sorted(groups.items()):print(k,len(x),round(st.mean(x),2))
if Path('tpm.gz').exists():
 ids={r['sample_alias']:r['sample_title'] for r in read('../../human71/SRP109126.tsv')}
 with gzip.open('tpm.gz','rt') as f:
  gene=next(x for x in csv.DictReader(f,delimiter='\t') if x['GeneID']=='101928092')
 with open('cytoplasm.csv','w') as h:
  w=csv.writer(h);w.writerow(['sample','TPM'])
  for k,v in gene.items():
   if '_cyto_' in ids.get(k,''):w.writerow([ids[k],v])

