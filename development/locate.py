import csv,subprocess,json,collections
from pathlib import Path
base=[collections.Counter() for _ in range(126)]
for r in csv.DictReader(open('mouse_candidates.csv')):
 if r['run']!='SRR5339943':continue
 for j,c in enumerate(r['dna']):base[3*int(r['first_aa_0'])+j][c]+=1
assert all(len(c)==1 and sum(c.values())>=2 for c in base)
ref=''.join(next(iter(c)) for c in base)
if __name__=='__main__':
 for build in ['mm39','mm10']:
  subprocess.run(['curl','-fsSL','--max-time','45','https://genome.ucsc.edu/cgi-bin/hgBlat?db='+build+'&type=DNA&output=json&userSeq='+ref,'-o',build+'.json'])
  if Path(build+'.json').exists():print(Path(build+'.json').read_text()[:510])
