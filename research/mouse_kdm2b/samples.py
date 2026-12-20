"""Verify GEO sample descriptions and link them to ENA identifiers."""
from pathlib import Path
import csv,subprocess as sp,sys,re,time
root=Path(sys.argv[1]);root.mkdir(exist_ok=True,parents=True)
data={r['run_accession']:r for r in csv.DictReader(open('../gse222464/runs.tsv'),delimiter='\t')}
assert len(data)==18
with open('samples.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n');w.writerow('run gsm tissue group replicate pairs genotype treatment age url'.split())
 for run,r in sorted(data.items(),reverse=True):
  title=r['sample_title']
  if 'Rnf2' in title:continue
  gsm=r['sample_alias']
  url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+gsm+'&targ=self&form=text&view=full'
  fpath=root/(gsm+'.txt')
  if not fpath.is_file():
   time.sleep(.5)
   sp.run(['curl','-fsSL','--retry','3',url,'-o',str(fpath)],check=True)
  text=fpath.read_text(errors='replace')
  assert '!Sample_title = '+title in text and '!Sample_series_id = GSE222464' in text
  fields=dict(x.split(': ',1) for x in re.findall(r'!Sample_characteristics_ch1 = (.*)',text) if ': ' in x)
  tissue='Cortex' if 'Cortex' in title else title.split(',')[0]
  group='Ctrl' if 'Ctrl' in title else 'cKO'
  assert group in title
  print(run,fields,flush=True)
  w.writerow([run,gsm,tissue,group,title[-1],r['read_count'],fields.get('genotype'),fields.get('treatment'),fields.get('time',fields.get('age')),url])
