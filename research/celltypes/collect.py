from pathlib import Path
import sys,csv,subprocess,concurrent.futures
sys.path.insert(0,'../neural')
from parallel import get
def select():
 for s in ['SRP074715','SRP150394','SRP063998']:
  path=Path(s+'.tsv')
  if not path.exists():
   subprocess.run(['curl','-fsSL',f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={s}&result=read_run&fields=run_accession,sample_title,experiment_title,library_strategy&format=tsv','-o',str(path)],check=True)
  for r in csv.DictReader(path.open(),delimiter='\t'):
   name=r['sample_title']
   if s=='SRP074715' and name not in ['Astrocytes','Cortical Neurons','Dopaminergic Neurons']:continue
   if s=='SRP063998' and not name.startswith('FB '):continue
   if s=='SRP150394':name=r['experiment_title'].split(': ')[-1]
   yield dict(run=r['run_accession'],study=s,label=name)
if __name__=='__main__':
 Path('coverage').mkdir(exist_ok=True)
 with concurrent.futures.ProcessPoolExecutor(12) as pool:list(pool.map(get,select()))
