from collect import select,Path,csv
from collections import defaultdict
import json,statistics,sys
d=defaultdict(list)
rows=list(select())
assert len(rows)==47
screen={r['run']:r for r in csv.DictReader(open(sys.argv[1]),delimiter='\t') if r['study'] in ('SRP063998','SRP074715','SRP150394')}
with open('runs.csv','w') as o:
 w=csv.writer(o);w.writerow('study run label marker all_joins recipe shared'.split())
 for row in sorted(rows,key=lambda r:r['run']):
  run=row['run']; s=row['study']; name=row['label']
  p=Path('coverage',run+'.json')
  if not p.exists():print('missing',run);continue
  data=json.load(p.open())
  def signal(a,b):
   return round(sum(max(0,min(b,y)-max(a,x))*z for chrom in ('chrX','chrY') for x,y,z in data[chrom])*1e9/data['total']/(b-a),4)
  a=signal(2584025,2584154); b=signal(2566028,2567292)
  r=screen.get(run,{})
  w.writerow([s,run,name,r.get('marker',''),r.get('all',''),a,b])
  d[s,name.split(' replicate')[0]].append((a,b))
with open('summary.csv','w') as o:
 w=csv.writer(o);w.writerow('study label runs detected median_recipe median_shared'.split())
 for (s,k),v in sorted(d.items()):
  row=[s,k,len(v),sum(x>0 for x,y in v),*[round(statistics.median(z),4) for z in zip(*v)]]
  print(row);w.writerow(row)
assert sum(map(len,d.values()))==47
