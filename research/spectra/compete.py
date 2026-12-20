from stream import *
exec(open('score.py').read().split('out=[]')[0])
import sys
source='partial.csv' if 'partial' in sys.argv else 'scores.csv'
queries={}
for row in csv.DictReader(open(source)):
 if row['target'] in ['A','B'] and row['passes_screen']=='True' and float(row['shuffle_tail'])<=0.01:
  queries[row['file'],int(row['scan'])]=row
print(len(queries),'screen positives')
spectra={}
for f in Path().glob('file*.mzXML.*'):
 if f.suffix not in ('.tmp','.retry','.jsonl'):continue
 name=f.name.split('.')[0]
 if name not in [k[0] for k in queries]:continue
 for l in open(f):
  if not l.endswith('\n'):continue
  scan,z,mz,cands,raw=json.loads(l)
  if (name,scan) in queries:
   peaks=sorted(sorted(struct.iter_unpack('>ff',base64.b64decode(raw)),key=lambda p:-p[1])[:50])
   spectra[name,scan]=((mz-H)*z,z,peaks)
bins={}
for k,(actual,z,peaks) in spectra.items():
 for iso in [0,1,2]:
  t=actual-iso*1.003355
  for i in range(int(t*0.99994),int(t*1.00006)+1):
   bins.setdefault(i,[]).append((k,t,iso))
seen=set();ranked={k:[] for k in spectra}
def process(s,acc):
 if not 6<=len(s)<=45 or 'U' in s or 'X' in s:return
 m=T+W+sum(map(mass.__getitem__,s))
 for k,t,iso in bins.get(int(m),()):
  if abs(m/t-1)>50e-6:continue
  if (s,k) in seen:continue
  seen.add((s,k));_,z,pp=spectra[k]
  v,n,f,ions=score(s,pp,z)
  ranked[k].append((round(v,4),acc,s,iso,round((t/m-1)*1e6,2),n,f))
for x in gzip.open('../peptide/human.fasta.gz','rt').read().split('>sp|')[1:]:
 lines=x.splitlines();p=''.join(lines[1:]);acc=lines[0].split('|')[0]
 parts=re.split('(?<=[RK])(?!P)',p)
 for i in range(len(parts)):
  for j in range(i+1,min(i+4,len(parts)+1)):
   s=''.join(parts[i:j])
   if len(s)<6 or len(s)>45:continue
   process(s,acc)
   if 'M' in s:
    for k,c in enumerate(s):
     if c=='M':process(s[:k]+'m'+s[k+1:],acc)
with open('competition.csv','w') as f:
 w=csv.writer(f);w.writerow(['file','scan','query','query_score','competitors','top_score','accession','alternative','isotope','ppm','breaks','fraction_top50'])
 for k,items in ranked.items():
  row=queries[k];b=max(items) if items else []
  w.writerow([*k,row['peptide'],row['score'],len(items),*b])
  print(k,row['peptide'],row['score'],len(items),b)
