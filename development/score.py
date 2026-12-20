from human import *
from collections import Counter
def tab():
 for f in sorted(Path('.').glob('SRR56*.hits')):
  id=f.stem;n=int(db[id]['read_count'])
  reads=[(int(m),s) for _,m,s in map(str.split,f.read_text().splitlines())]
  for k in (21,30):
   for strand in ('sense','opposite'):
    for mode in ('all','distinct'):
     counts=[]
     for i,x in enumerate(segments):
      t=rc(x) if strand=='sense' else x
      a=[s for m,s in reads if m&(1<<i) and any(s[j:j+k] in t for j in range(len(s)-k+1))] if i!=6 else []
      counts.append(len(set(a)) if mode=='distinct' else len(a))
     yield [id,db[id]['sample_title'],n,k,strand,mode]+counts+[round(c*1e8/n,3) for c in counts]+[round(counts[0]/c,4) if c else '' for c in counts[1:4]]
if __name__=='__main__':
 with open('human_counts.csv','w') as out:
  w=csv.writer(out);w.writerow(['run','sample','reads','k','strand','mode']+names[:6]+['excluded_repetitive']+names[7:9]+[s+'_per100M' for s in (names[:6]+['excluded_repetitive']+names[7:9])]+['recipe_over_'+s for s in names[1:4]])
  for row in tab():
   w.writerow(row)
   if row[3]==21 and row[5]=='all':print(row[0],row[4],row[6:15],row[-3:])
