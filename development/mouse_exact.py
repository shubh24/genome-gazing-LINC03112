import csv,collections,subprocess as sp,time,concurrent.futures
from pathlib import Path
from mouse_score import db,rc
base=[collections.Counter() for _ in range(126)]
for r in csv.DictReader(open('mouse_candidates.csv')):
 if r['run']!='SRR5339943':continue
 for j,c in enumerate(r['dna']):base[3*int(r['first_aa_0'])+j][c]+=1
assert all(len(c)==1 and sum(c.values())>=2 for c in base)
ref=''.join(next(iter(c)) for c in base)
Path('mouse.keys').write_text(''.join('1 '+s[i:i+21]+'\n' for s in (ref,rc(ref)) for i in range(len(ref)-20)))
def run(id):
 result=Path(id+'.exact')
 if not result.exists():
  with open(id+'.pending','w') as o,open(id+'.exactlog','w') as log:
   p=sp.Popen(['../aws-runs/vdb-dump',str(Path(id).resolve()),'-C','READ','-f','tab'],stdout=sp.PIPE)
   q=sp.run(['./pairscan','mouse.keys'],stdin=p.stdout,stdout=o,stderr=log)
   p.stdout.close();assert p.wait()==q.returncode==0
  assert Path(id+'.exactlog').read_text().splitlines()[-1]=='total '+db[id]['read_count']
  Path(id+'.pending').rename(result)
 items=[l.split() for l in result.read_text().splitlines()]
 if items:
  records=sp.check_output(['../aws-runs/vdb-dump',str(Path(id).resolve()),'-C','READ','-R',','.join(x[0] for x in items),'-f','tab'],text=True)
  assert records.splitlines()==[x[2] for x in items]
 row=[id,db[id]['sample_title'],int(db[id]['read_count'])]
 for k in [21,30,40]:
  seqs=[]
  for n,flag,s in items:
   mid=len(s)//2
   if any(t[j:j+k] in ref or t[j:j+k] in rc(ref) for t in (s[:mid],s[mid:]) for j in range(mid-k+1)):seqs.append(s)
  row.extend([len(seqs),len(set(seqs)),round(1e8*len(seqs)/row[2],3)])
 print(row,flush=True);return row
pending={'SRR533994'+str(i) for i in range(6)}
with concurrent.futures.ThreadPoolExecutor(2) as pool:
 jobs=[]
 for _ in range(720):
  for r in list(pending):
   if Path(r).exists():jobs.append(pool.submit(run,r));pending.remove(r)
  if not pending:break
  time.sleep(5)
 with open('mouse_counts.csv','w') as out:
  w=csv.writer(out);w.writerow(['run','stage','pairs']+[field+str(k) for k in [21,30,40] for field in ('total','distinct','per100M_')])
  for row in sorted(j.result() for j in jobs):w.writerow(row)
