"""Estimate frame from the original four prefixes. Use the published E008 offsets."""
import csv,sys
from collections import Counter
from pathlib import Path

root=Path(sys.argv[1])
out=[]
for r in csv.DictReader(open('../pause/peaks.csv')):
 if r['filter']!='all' or r['site']!='P':continue
 run=r['run']
 offsets={int(x['tag_position']):int(x['best_offset']) for x in csv.DictReader(open('../pause/calibration.csv')) if x['run']==run and x['used']=='True'}
 controls=set()
 for row in (root/(run+'.control')).read_text().splitlines()[:15000]:
  what,g,d,t,s=row.split()
  if what!='2' or int(t) not in offsets:continue
  x=int(d)+offsets[int(t)]
  if -27<=x<=-9:controls.add((s,x))
 items=[]
 for row in (root/(run+'.target')).read_text().splitlines():
  rec,x,y,n,s=row.split()
  t=s.find('ATCGTA',27)
  if t in offsets:
   items.append((s,int(y)-int(x)+offsets[t]))
 assert len(items)==int(r['count'])
 ctrl=Counter(x%3 for s,x in controls)
 for mode,v in [('all',items),('distinct',set(items))]:
  for end in [34,27,42]:
   w=[p for s,p in v if 3<=p<end*3]
   f=Counter(p%3 for p in w)
   out.append([run,mode,end,len(v),len(w),len(set(w)),f[0],f[1],f[2],ctrl[0],ctrl[1],ctrl[2]])
with open('rat_frame.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow('run filter final_codon all_p_sites in_window positions frame_A frame1 frame2 control_A control1 control2'.split())
 w.writerows(out)
