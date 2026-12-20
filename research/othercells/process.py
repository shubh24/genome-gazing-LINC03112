import csv,collections,re
csv.field_size_limit(10000000)
from pathlib import Path
def read(f):return csv.DictReader(open(f),delimiter='\t',quoting=csv.QUOTE_NONE)
joins={int(r['end']):{k:int(n) for k,n in (v.split(':') for v in r['samples'].split(',') if v)} for r in read(Path(__file__).with_name('nearby.tsv')) if r['start']=='2567293' and r['strand']=='-'}
keys=[2583843,2609105,2570010,2604999]
total=collections.Counter()
for j in joins.values():total.update(j)
if __name__=='__main__':
 stats=collections.defaultdict(lambda:[0,0,0,0,0,''])
 with open('summary.tsv','w') as f:
  w=csv.writer(f,delimiter='\t');w.writerow('run study marker sum other1 other2 other3 n title attrs'.split())
  for r in read('samples.tsv'):
   k=r['rail_id'];a=stats[r['study']];m=joins[keys[0]].get(k,0);n=total[k];a[0]+=1;a[1]+=m;a[2]+=n;a[3]+=int(n>=5);a[4]+=int(m>=3);a[5]=r['study_title']
   if re.search('differe|stem cell|myogen|cardio|pancrea|hepatoc|erythro|osteogen|adipo|myotube|retina|organoid|myeloid|muscle',r['study_title'],re.I):w.writerow([r['external_id'],r['study'],m,n,*[joins[z].get(k,0) for z in keys[1:]],r['num_spots'],r['sample_title'] or r['experiment_title'],r['sample_attributes'][:350]])
 with open('stats.tsv','w') as f:
  for k,a in sorted(stats.items(),key=lambda x:-x[1][3]):print(k,*a,sep='\t',file=f)
