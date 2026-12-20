import gzip,subprocess,collections,csv,json
from pathlib import Path
chrom=b''.join(gzip.open('/tmp/linc-chr19.gz').read().splitlines()[1:]).upper()
assert len(chrom)==58617616
genes={}
for line in gzip.open('/tmp/linc-refGene.gz','rt'):
 f=line.split()
 if f[2]!='chr19' or not f[1].startswith('NM_') or f[13:15]!=['cmpl','cmpl']:continue
 a,b=map(int,f[6:8]);ex=list(zip(*[map(int,x.strip(',').split(',')) for x in f[9:11]]))
 s=b''.join(chrom[max(i,a):min(j,b)] for i,j in ex if i<b and j>a)
 if f[3]=='-':s=s.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
 if s.startswith(b'ATG') and len(s)%3==0 and s[-3:] in [b'TAA',b'TAG',b'TGA'] and len(s)>len(genes.get(f[12],b'')):genes[f[12]]=s
print(len(genes),'genes',flush=True)
idx={}
for g,s in genes.items():
 for i in range(45,len(s)-66):
  k=s[i:i+21];idx[k]=i%3 if k not in idx else -1
print(len(idx),'keys',flush=True)
import sys,itertools
sys.path.insert(0,'../../rna-pairs')
from fields import sub,rc
ref=rc(sub(2583900,2584354)).encode()
assert ref[94:97]==ref[200:203]==b'ATG'
for start,stop in [(94,313),(200,326)]:
 assert next(k for k in range(start,len(ref),3) if ref[k:k+3] in [b'TAA',b'TGA',b'TAG'])==stop
runlist=[13,14,17,18,21,22]
with open('controls.csv','w') as a,open('targets.csv','w') as b,open('summary.csv','w') as out:
 w=csv.writer(a);w.writerow(['sample','raw_records','adapter_index','control0','control1','control2','share','pass'])
 z=csv.writer(b);z.writerow(['sample','copies','raw_start','adapter_index','target_phase','control_phase','inferred_frame','pass'])
 v=csv.writer(out);v.writerow(['sample','distinct_21','shared_window_with_tag','control_n100','strong_A','strong_B','strong_other','loose_A','loose_B','loose_other'])
 for i in runlist:
  r='SRR56809'+str(i)
  p=Path(r+'.prefix.gz')
  if i==13 and p.stat().st_size<79691:p=Path('stem13.gz')
  limits={13:452542,14:2146110,17:2082165,18:625507,21:3000000,22:509404}
  tag={13:b'ATCGT',17:b'CGTAA',21:b'GATCA'}[i-(i%2==0)]+b'AGAT'
  c=collections.defaultdict(collections.Counter);seen=set();n=0
  try:
   with gzip.open(p) as fh:
    for h in fh:
     if n>=limits.get(i,3000000):break
     s=fh.readline().strip();fh.readline();q=fh.readline().strip()
     if len(q)!=51:break
     assert len(s)==51 and h.startswith(b'@'+r.encode()+b'.')
     n+=1
     phase=idx.get(s[3:24],-1)
     if phase<0 or s in seen:continue
     t=s.find(tag,24)
     if t<0:continue
     seen.add(s);c[t][phase]+=1
  except (EOFError,FileNotFoundError):pass
  if i==22 and n<509404:
   c.clear()
   for row in csv.DictReader(open('fallback.csv')):
    if row['sample']==r:
     c[int(row['adapter_index'])].update({k:int(row['control'+str(k)]) for k in range(3)})
   n=509404
  if n<3000000 and i==21:
   c.clear()
   for row in csv.DictReader(open('../../neuron/control.csv')):
    if row['sample']=='neuron':
     c[int(row['adapter_index'])].update({k:int(row[col]) for k,col in enumerate(['same_phase0','phase1','phase2'])})
   n=3000000
  for t,q in sorted(c.items()):
   share=max(q.values())/sum(q.values())
   w.writerow([r,n,t,q[0],q[1],q[2],round(share,3),sum(q.values())>=100 and share>=0.6])
  f={13:'../../stem',21:'../../neuron'}.get(i,'../../aws-runs/'+r+'-results')
  seq=collections.Counter(s for _,d,s in map(bytes.split,open(f+'/candidates.tsv','rb')) if any(s[j:j+21] in ref[200:329] for j in range(31)))
  use=good=0;h=collections.Counter();l=collections.Counter()
  for s,copies in seq.items():
   t=s.find(tag,24)
   at=ref.find(s[3:24],200,313)
   if t<0 or at<0:continue
   d=at-203;use+=1
   q=c[t];mode,m=q.most_common(1)[0] if q else (None,0)
   total=sum(q.values())
   if total>=100:good+=1
   frame=(d-mode)%3 if q else None
   strong=total>=100 and m/total>=.60
   if strong:h[frame]+=1
   if total>=100 and m/total>=.50:l[frame]+=1
   z.writerow([r,copies,d,t,d%3,mode,frame,strong])
  row=[r,len(seq),use,good]+[cnt[x] for cnt in [h,l] for x in (0,2,1)]
  v.writerow(row);print(row,n,flush=True)
