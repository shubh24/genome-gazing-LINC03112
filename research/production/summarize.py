from statistics import mean
from pathlib import Path
import csv,sys,gzip,hashlib
ids={r['sample_alias']:r['sample_title'] for r in csv.DictReader(open('../../human71/SRP109126.tsv'),delimiter='\t')}
src=Path(sys.argv[1])
print(hashlib.sha256(src.read_bytes()).hexdigest())
gene,=[r for r in csv.DictReader(gzip.open(src,'rt'),delimiter='\t') if r['GeneID']=='101928092']
tpm={ids[k]:float(v) for k,v in gene.items() if '_cyto_' in ids.get(k,'') or '_nuc_' in ids.get(k,'')}
assert len(tpm)==16
cov={r['sample']:r for r in csv.DictReader(open('region.csv')) if r['total']!='missing'}
with open('summary.csv','w') as f:
 w=csv.writer(f); w.writerow('stage fraction tpm1 tpm2 mean_tpm coverage_runs recipe shared alternate intron upstream'.split())
 for s in ['hesc','npc','neu14','neu50']:
  for frac in ['nuc','cyto']:
   names=[f'{s}_{frac}_rep{i}' for i in (1,2)]
   values=[tpm[x] for x in names]
   subset=[cov[x] for x in names if x in cov]
   w.writerow([s,frac,*values,round(mean(values),6),len(subset),*[round(mean(float(r[k]) for r in subset),5) for k in ('recipe','shared','alternate','intron','upstream')]])
