"""Run after fetch.py. Retrieve only RNA sample titles and aggregate join counts."""
from pathlib import Path
import csv,json,statistics as st,subprocess,sys,io
regs=dict(recipe=(2584025,2584154),start_side=(2584154,2584611),join_side=(2583843,2584025),shared=(2566028,2567292),alternate=(2609105,2609183),intron=(2583504,2583633),upstream=(2584700,2584829))
files=sorted(Path('coverage').glob('SRR*.json'))
assert len(files)==53
studies=sorted({json.load(p.open())['url'].split('/')[-1].split('_')[-2].split('.')[-1] for p in files})
assert len(studies)==4,studies
meta={}
for study in studies:
 url='https://www.ebi.ac.uk/ena/portal/api/filereport?accession='+study+'&result=read_run&fields=run_accession,sample_title,sample_alias,study_title,read_count,library_strategy&format=tsv'
 txt=subprocess.check_output(['curl','-fsSL','--retry','2',url],text=True)
 for r in csv.DictReader(io.StringIO(txt),delimiter='\t'):
  meta[r['run_accession']]=(study,r['sample_alias'],r['sample_title'],r['read_count'])
screen=Path(sys.argv[1] if len(sys.argv)>1 else '../neural/screen.tsv')
joins={r['run']:r for r in csv.DictReader(screen.open(),delimiter='\t') if r['study'] in studies}
with open('runs.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow(['study','sample','title','spots','run','marker','joins','bases',*regs,'ratio'])
 for p in files:
  run=p.stem
  j=joins.get(run,{})
  d=json.load(p.open())
  values={k:1e9*sum(max(0,min(v,b)-max(u,a))*c for ch in ['chrX','chrY'] for a,b,c in d[ch])/((v-u)*d['total']) for k,(u,v) in regs.items()}
  w.writerow([*meta[run],run,j.get('marker',''),j.get('all',''),d['total'],*[round(x,6) for x in values.values()],round(values['recipe']/values['shared'],6)])
