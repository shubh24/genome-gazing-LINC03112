import csv,subprocess as sp,json,sys,time
from pathlib import Path
from collections import Counter
p=Path(sys.argv[1])
pairs=Counter();sizes=Counter()
for row in csv.DictReader(open('samples.csv')):
 assert row['group']==row['treatment'] and row['age']=='postnatal Day 0'
 assert row['genotype']=={'Ctrl':'Kdm2bfl/+ or Kdm2bfl/fl','cKO':'Kdm2bEmx1-delta-CxxC'}[row['group']]
 run=row['run'];j=p/(run+'.json')
 if not j.exists():
  sp.run(['curl','-fsSL','--retry','3','https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc='+run,'-o',str(j)],check=True)
  time.sleep(.5)
 file,=[x for x in json.loads(j.read_text())['result'][0]['files'] if x['name']==run]
 pairs[row['tissue'],row['group']]+=int(row['pairs'])
 sizes[run]=int(file['size'])
print(pairs,sum(pairs.values()),sum(sizes.values()))
