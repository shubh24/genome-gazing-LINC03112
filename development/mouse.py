import csv,subprocess as sp,concurrent.futures,time
from pathlib import Path
db={r['run_accession']:r for r in csv.DictReader(open('mouse.tsv'),delimiter='\t')}
def run(r):
 n=int(db[r]['read_count']);size=int(db[r]['base_count'])//n
 with open(r+'.progress','w') as log,open(r+'.tmp','w') as out:
  p=sp.Popen(['../aws-runs/vdb-dump',str(Path(r).resolve()),'-C','READ','-f','tab'],stdout=sp.PIPE)
  q=sp.run(['./homolog'],stdin=p.stdout,stdout=out,stderr=log)
  p.stdout.close();assert p.wait()==q.returncode==0
 assert Path(r+'.progress').read_text().splitlines()[-1]=='total '+str(n)
 assert all(len(row.split()[1])==size for row in open(r+'.tmp'))
 Path(r+'.tmp').rename(r+'.mouse');print(r,'complete',flush=True)
pending={'SRR533994'+str(i) for i in range(6) if not Path('SRR533994'+str(i)+'.mouse').exists()}
with concurrent.futures.ThreadPoolExecutor(3) as pool:
 jobs=[]
 for _ in range(720):
  for r in list(pending):
   if Path(r).exists():jobs.append(pool.submit(run,r));pending.remove(r)
  if not pending:break
  time.sleep(5)
 for j in jobs:j.result()
