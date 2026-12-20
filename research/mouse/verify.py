import csv,subprocess,hashlib
from pathlib import Path
from splice import split,rc
base=Path('/tmp/linc-mouse-isoforms')
old={r['run']:r for r in csv.DictReader(open('../../development/mouse129.csv'))}
with open('verified.csv','w') as h:
 w=csv.writer(h);w.writerow(['run','pairs','marker_hits','join_pairs_checked','pairfile_sha256'])
 data=list(csv.DictReader(open('mouse_summary.csv')))
 assert len(data)==6
 for r in data:
  run=r['run'];p=Path(run+'.pairs')
  assert r['A30']==old[run]['total30'] and r['pairs']==old[run]['pairs']
  checks=[]
  for row in open(p):
   idx,_,s=row.split();l=len(s)//2
   if set(split(rc(s[:l]))) or set(split(s[l:])):checks.append((idx,s))
  if checks:
   out=subprocess.check_output(['vdb-dump',str(base/run),'-C','READ','-R',','.join(i for i,s in checks),'-f','tab'],text=True)
   assert out.splitlines()==[s for i,s in checks]
  w.writerow([run,r['pairs'],r['A30'],len(checks),hashlib.sha256(p.read_bytes()).hexdigest()])
