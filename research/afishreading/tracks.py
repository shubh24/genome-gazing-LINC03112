"""Compare A, dhrsx and two separate sets of positive controls."""
from collections import defaultdict
import csv, gzip, math, re, pathlib
import pyBigWig
from matched import verified,save
from fetch import A, WORK, STAGES

def ref(db):
 """Return the first complete plus-strand NM accession per coding gene."""
 records=[]
 for r in csv.reader(gzip.open(WORK/(db+'.ref.gz'),'rt'),delimiter='\t'):
  if not (r[1].startswith('NM_') and re.fullmatch('chr[1-9][0-9]?',r[2])
          and r[3]=='+' and r[13:15]==['cmpl','cmpl']): continue
  x,y=map(int,r[6:8])
  cds=[(max(x,i),min(y,j)) for i,j in zip(*[map(int,k.strip(',').split(',')) for k in r[9:11]])
         if j>x and i<y]
  if not cds or sum(j-i for i,j in cds)%3!=0: continue
  assert cds[0][0]==x and cds[-1][1]==y
  records.append((r[1],r[12],r[2],cds))
 controls=[]
 seen=set()
 for acc,name,c,cds in sorted(records):
  if name=='dhrsx':
   if acc.split('.')[0]=='NM_001256719': target=c,cds
   continue
  if name in seen: continue
  seen.add(name)
  controls.append((c,cds))
 return target,sorted(controls)

def split(train,c):
 return int(c[3:])%2==(0 if train else 1)

def counts(rows,left,right,phase=0):
 # left inclusive, right exclusive. phase is the expected offset modulo 3.
 n=[0,0,0]
 v=[0.,0.,0.]
 for i,h in rows:
  if left<=i<right:
   q=(i-phase)%3
   n[q]+=1;v[q]+=h
 return n,v

def signal(bw,c,x,y,anchor,rev=False):
 if c not in bw.chroms(): return []
 return [(k-anchor,abs(v)) for a,b,v in (bw.intervals(c,x,y) or [])
         for k in range(max(x,a),min(y,b)) if abs(v)>0]

def calibration(bw,controls,s,table,stop):
 phases=[]
 for train in (True,False):
  category='training' if train else 'validation'
  genes=0; regions=0; ends=0
  n=[0]*3;v=[0.]*3; end=defaultdict(list)
  last=defaultdict(int)
  for c,cds in controls:
   if not split(train,c): continue
   x,y=cds[0]
   if y-x>=90 and x>=last[c,'first']:
    last[c,'first']=y
    regions+=1
    obs=signal(bw,c,x+30,y-30,x)
    if obs:genes+=1
    for i,h in obs:
     n[i%3]+=1;v[i%3]+=h
   x,y=cds[-1]
   if y-x>=45 and y-36>=last[c,'end']:
    last[c,'end']=y+4
    ends+=1
    for i,h in signal(bw,c,y-36,y+4,y-3):
     end[i].append(h)
  assert sum(n) and sum(v)
  frac=[x/sum(n) for x in n]
  weights=[x/sum(v) for x in v]
  use=[j for j in range(3) if min(frac[j],weights[j])>=.50 and sum(n)>=100]
  phase=use[0] if len(use)==1 else None
  phases.append(phase)
  table.append([s,category,regions,genes,*n,*v,*[round(x,6) for x in frac+weights],phase])
  for i in range(-33,7):
   stop.append([s,category,ends,i,len(end[i]),sum(end[i])])
 return phases[0] if phases[0]==phases[1] else None

def downstream(bw,target):
 c,cds=target; D=[];off=0
 for x,y in cds:
  D.extend((off+j,h) for j,h in signal(bw,c,x,y,x))
  off+=y-x
 return D,off

def records(s,c,rows,offset,table,L=None):
 if c=='dhrsx':
  windows=[('dhrsx',0,L-3),('dhrsx_interior',30,L-33),('dhrsx_stop',L-3,L)]
 else:
  windows=[('A',0,126),('A_interior',6,120),('third1',0,42),('third2',42,84),
           ('third3',84,126),('last3',117,126),('last',123,126),('stop',126,129),
           ('before',-180 if c=='chr1' else -194,0),('after',129,165)]
  if c=='chr9': windows.extend([('alt_overlap',0,67),('after_alt',70,126)])
 for name,x,y in windows:
  n,v=counts(rows,x,y)
  table.append([s,c,name,x,y-1,*n,*v,sum(n),sum(v),offset,
     n[offset] if offset is not None else '',v[offset] if offset is not None else ''])

def summarize(stages,db,old,prefix=''):
 target,controls=ref(db)
 cal=[];ends=[];windows=[];obs=[];meta=[];shift=[];dhrsx=[]
 for s,(f,r) in stages.items():
  with pyBigWig.open(str(f)) as bw,pyBigWig.open(str(r)) as rev:
   offset=calibration(bw,controls,s,cal,ends)
   print(s,offset,cal[-1],flush=True)
   for direction,track in [('fwd',bw),('rev',rev)]:
    h=track.header()
    meta.append([s,direction,h['nBasesCovered'],h['sumData'],h['maxVal']])
    for c,x in old.items():
     rows=signal(track,c,x-250,x+166,x)
     for j,h in rows:
      obs.append([s,direction,c,x+j+1,j,j//3+1,j%3,h])
     if direction=='fwd':
      records(s,c,rows,offset,windows)
      for correction in (-1,0,1):
       shifted=[(j+correction,h) for j,h in rows]
       n,v=counts(shifted,0,126)
       thirds=[counts(shifted,l,l+42)[0][0] for l in (0,42,84)]
       flag=int(n[0]>=6 and min(thirds)>0 and 2*n[0]>sum(n) and 2*v[0]>sum(v))
       shift.append([s,c,correction,*n,*v,*thirds,
        sum(h for j,h in shifted if j==123),sum(h for j,h in shifted if j==126),flag])
   D,L=downstream(bw,target)
   records(s,'dhrsx',D,offset,windows,L)
   dhrsx.extend([s,k,h] for k,h in D)
 for nm,labels,t in [
  ('calibration','stage subset regions occupied_regions sites0 sites1 sites2 sum0 sum1 sum2 ratio0 ratio1 ratio2 weighted0 weighted1 weighted2 validated_offset',cal),
  ('ends','stage subset genes relative_to_stop sites sum',ends),
  ('windows','stage locus region first last sites0 sites1 sites2 sum0 sum1 sum2 sites sum offset calibrated_sites calibrated_sum',windows),
  ('observations','stage strand chrom genomic_one_based relative_to_A codon one_of_three_zero_based signal',obs),
  ('tracks','stage strand bases header_sum header_max',meta),
  ('shift','stage chrom correction sites0 sites1 sites2 sum0 sum1 sum2 third1_sites0 third2_sites0 third3_sites0 last_first_stop_minus3 stop_first screen',shift),
  ('dhrsx','stage coding_base_zero_based signal',dhrsx)]:
  save(prefix+nm,labels,t)

if __name__=='__main__':
 old=verified()
 stages={s:(WORK/(s+'_fwd.bw'),WORK/(s+'_rev.bw')) for s in reversed(STAGES)}
 summarize(stages,'danRer7',old)
