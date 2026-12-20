# Compare best scores across spectra against 499 permutation targets per peptide.
exec(open('score.py').read().split('out=[]')[0])
import sys
records={s:[] for s in pep if pep[s] in ('A','B')}
for f in sorted(Path().glob('file*.mzXML.*')):
 if f.suffix!='.jsonl' and not ('partial' in sys.argv and f.suffix in ['.tmp','.retry']):continue
 for l in open(f):
  if not l.endswith('\n'):continue
  scan,z,mz,cands,raw=json.loads(l)
  for s,iso,ppm in cands:
   if s not in records or abs(ppm)>10 or iso!=0:continue
   pp=sorted(sorted(struct.iter_unpack('>ff',base64.b64decode(raw)),key=lambda p:-p[1])[:50])
   records[s].append((pp,z,f.name.split('.')[0],scan))
with open('screen_null.csv','w') as f:
 w=csv.writer(f);w.writerow(['frame','fragment','scans','best_score','best_file','best_scan','null_targets','empirical_tail'])
 for s,scans in records.items():
  if not scans:w.writerow([pep[s],s,0]);continue
  def best(u):
   return max((score(u,pp,z)[0],name,num) for pp,z,name,num in scans)
  v,fn,sn=best(s);D=decoys(s)
  q=(1+sum(best(u)[0]>=v for u in D))/(len(D)+1)
  w.writerow([pep[s],s,len(scans),round(v,4),fn,sn,len(D),round(q,4)])
