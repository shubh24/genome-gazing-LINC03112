from fields import *
import subprocess as sp,csv,time,collections,hashlib,sys
db={r['run_accession']:r for r in csv.DictReader(open('../aws-runs/expected.tsv'),delimiter='\t')}
tool='../aws-runs/vdb-dump'
def measure(run):
 meta=json.load(open(run+'.json'))['result'][0]['files'][0]
 assert Path(run).stat().st_size==meta['size']
 count=int(db[run]['read_count'])
 print(time.ctime(),run,'scanning',flush=True)
 with open(run+'.hits','w') as out,open(run+'.progress','w') as progress:
  p=sp.Popen([tool,str(Path(run).resolve()),'-C','READ','-f','tab'],stdout=sp.PIPE)
  q=sp.run(['./scan','keys.txt'],stdin=p.stdout,stdout=out,stderr=progress)
  p.stdout.close()
  assert p.wait()==q.returncode==0
 assert Path(run+'.progress').read_text().splitlines()[-1]=='total '+str(count)
 cand=[l.split() for l in Path(run+'.hits').read_text().splitlines()]
 assert len(set(r[0] for r in cand))==len(cand)
 for i in range(0,len(cand),300):
  block=cand[i:i+300]
  check=sp.check_output([tool,str(Path(run).resolve()),'-C','READ','-R',','.join(x[0] for x in block),'-f','tab'],text=True)
  assert check.splitlines()==[x[2] for x in block]
 hits=collections.defaultdict(list)
 with open(run+'.matches.csv','w') as out:
  w=csv.writer(out);w.writerow(['record','features'])
  for n,m,s in cand:
   tags=flags(s)
   if not tags:continue
   w.writerow([n,' '.join(tags)])
   for k in tags:hits[k].append(s)
 result=dict(run=run,reads=count,sample=db[run]['sample_title'],archive_md5=meta['md5'],verified_records=len(cand))
 for k in ['recipe21','recipe30']+list(map(str,ends)):
  result[k]=len(hits[k]);result[k+'_distinct']=len(set(hits[k]))
 print(time.ctime(),result,flush=True)
 Path(run+'.measured.json').write_text(json.dumps(result,indent=2))
pending=['SRR56809'+str(i) for i in [15,19,23,16,24,20] if not Path(f'SRR56809{i}.measured.json').exists()]
while pending:
 ready=[x for x in pending if Path(x).is_file()]
 if not ready:time.sleep(10);continue
 for x in ready:
  measure(x);pending.remove(x)
