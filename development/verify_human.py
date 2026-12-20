from human import *
for i in [15,16,19,23,24,20]:
 r='SRR56809'+str(i)
 f=Path(r+'.hits')
 while not f.exists():time.sleep(5)
 rows=[(n,s) for n,m,s in map(str.split,open(f)) if int(m)&9 or int(m)>=512]
 assert len({n for n,s in rows})==len(rows)
 for start in range(0,len(rows),250):
  block=rows[start:start+250]
  raw=sp.check_output(['../aws-runs/vdb-dump',str(root/r),'-C','READ','-R',','.join(n for n,s in block),'-f','tab'],text=True)
  assert raw.splitlines()==[s for n,s in block]
 print(r,len(rows),'checked',sum(rc(joins[0][39:63]) in s for n,s in rows),'junction',flush=True)
