"""Short-read and long-read diagnostics near the beginning of mouse A."""
from pathlib import Path
from collections import Counter
import csv,sys
from dna import rc,write
short_dir,long_dir=map(Path,sys.argv[1:3])
seq=Path('../mouse/window.txt').read_text()
target=seq[3000:3129]
ref={n:seq[3000-n:3021] for n in (0,3,4,10,20)}
rows=[]
for r in csv.DictReader(open('../mouse/mouse_summary.csv')):
 run=r['run'];ids=set();support={n:set() for n in ref}
 for line in (short_dir/(run+'.pairs')).read_text().splitlines():
  rec,fl,s=line.split();h=len(s)//2
  for t in (rc(s[:h]),s[h:]):
   if any(t[i:i+30] in target for i in range(h-29)):ids.add(rec)
   for n,x in ref.items():
    if x in t:support[n].add(rec)
 assert len(ids)==int(r['A30'])
 rows.append([run,r['sample'],len(ids),*[len(support[n]) for n in ref]])
write('mouse_short','run stage A30 first21 upstream3 upstream4 upstream10 upstream20',rows)
long=list(csv.DictReader(open('../othercells/linked.csv')))
up={(r['run'],r['record']):r for r in csv.DictReader(open('../othercells/upstream.csv'))}
selected={(r['run'],r['record']):r for r in long if 'A ' in r['feature_set'] and 'join1' in r['feature_set'] and 'join2' in r['feature_set'] and int(r['chain_start'])<=10 and int(r['chain_end'])>=370 and float(r['chain_identity'])>=.85 and int(r['chain_score'])>int(r['genomic_score']) and int(r['recipe_start'])==0 and int(r['recipe_end'])==129}
assert len(selected)==6
rows=[]
for run in sorted(set(k[0] for k in selected)):
 for line in (long_dir/(run+'.hits')).open():
  rec,_,_,s=line.split()
  if (run,rec) not in selected:continue
  r=selected[run,rec]
  s=rc(s) if r['direction']=='-' else s
  p=s[:65].find(target[:12])
  assert p>=0
  n=0
  while p>n and s[p-n-1]=='G':n+=1
  nref=0
  while p>nref and s[p-nref-1]==seq[3000-nref-1]:nref+=1
  rows.append([run,r['stage'],rec,up[run,rec]['upstream_genomic_start'],p,n,nref,'GTATCAAC' in s[:p]])
write('mouse_ends','run pool record aligned_start letters_before_A terminal_Gs exact_upstream short_motif',rows)
