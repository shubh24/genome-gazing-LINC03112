"""Summarise the public DANIO-CODE signals. Coordinates are 0-based, right-open."""
from fish_fetch import *
from dna import write
from statistics import median
from collections import defaultdict,Counter
regions=[
 ('A1','chr1',C1,C1+129),
 ('A9','chr9',C9,C9+129),
 ('later1','chr1',33468185,33468185+129),
 ('later9','chr9',55705073,55705073+129),
 ('near1','chr1',C1-129,C1),
 ('near9','chr9',C9-129,C9),
 ('skip1','chr1',33401773,33401773+129)]
probes=[
 ('with1','chr1',33383672-100,33383673+101),
 ('with9','chr9',55648885-100,55649012+101),
 ('without1','chr1',33401773-100,33401773+101)]
def measure(data,c,a,b):
 pairs=[(max(0,min(b,y)-max(a,x)),abs(v)) for x,y,v in data[c]]
 n=sum(w for w,v in pairs if v>0)
 assert n<=b-a
 return n,round(sum(w*v for w,v in pairs)/(b-a),8)
def label(t):
 name=t['bigDataUrl']
 sample=name.split('_')[0]
 stage=t['subGroups'].split('enstage=')[1].split()[0]
 study=t['longLabel'].split(', ')[-1]
 if 'unfertilized_egg' in t['longLabel']:stage='38_unfertilized_egg'
 return [study,stage,sample]
data_rows=[];cage_rows=[];summary=[];sources=[]
for t in select():
 name=t['bigDataUrl'];file=work/(name+'.json')
 data=json.loads(file.read_text())
 assert sorted(data)==['chr1','chr9']
 sources.append([name,'region_json',hashlib.sha256(file.read_bytes()).hexdigest()])
 if t not in cage:
  vals=[measure(data,ch,a,b) for _,ch,a,b in regions]
  data_rows.append([*label(t),name.split('_')[-1].split('.')[0],*[n for n,v in vals],*[v for n,v in vals]])
  continue
 cluster=next(r for r in tracks if r.get('parent','').startswith('CAGE-seqregionsviewtrack') and label(r)[2]==label(t)[2])
 c=cluster['bigDataUrl']
 assert label(t)==label(cluster)
 with pyBigWig.open(str(work/c)) as bb:
  nclusters=[];signal=[]
  for lab,ch,a,b in probes:
   ext=bb.entries(ch,a,b) or []
   nclusters.append(sum(s.split('\t')[2]=='+' for i,j,s in ext))
   signal.append(measure(data,ch,a,b)[0])
  assert bb.chroms('chr1')==59578282
 sources.append([c,'entire_bb',hashlib.sha256((work/c).read_bytes()).hexdigest()])
 cage_rows.append([*label(t),*nclusters,*signal])
fields='study stage sample strand '+' '.join(k+'_bases' for k,*_ in regions)+' '+' '.join(k+'_mean' for k,*_ in regions)
write('fish_rna',fields,sorted(data_rows))
write('fish_cage','study stage sample clusters_with1 clusters_with9 clusters_without1 signal_bases_with1 signal_bases_with9 signal_bases_without1', sorted(cage_rows))
write('fish_files','track hash_scope sha256',sorted(sources))
groups=defaultdict(list)
for study,stage,code,strand,*values in data_rows:
 groups[study,stage,strand].append(values)
for (study,stage,strand),values in sorted(groups.items()):
 gt0=[sum(x[j]>0 for x in values) for j in range(len(regions))]
 gt100=[sum(x[j]>=100 for x in values) for j in range(2)]
 complete=[sum(x[j]==129 for x in values) for j in range(2)]
 med=[median(x[j] for x in values) for j in range(2)]
 summary.append([study,stage,strand,len(values),*gt0,*gt100,*complete,*med])
write('fish_stage','study stage strand tracks '+' '.join(k+'_any' for k,*_ in regions)+' A1_100 A9_100 A1_full A9_full median_bases1 median_bases9',summary)
# Review contiguous groups of stages after inspection. These are descriptive only.
binned=[]
for strand in ['pos','neg']:
 for first,last in [(0,25),(27,29),(31,35)]:
  vv=[v for st,stage,code,s,*v in data_rows if st=='PRJEB12982' and s==strand and first<=int(stage[:2])<=last]
  dense=[v for v in vv if v[2]>=100]
  binned.append([strand,first,last,len(vv),*[sum(v[j]>=bound for v in vv) for j in [0,1] for bound in [1,100,129]],
                 sum(v[2]>0 for v in vv),len(dense),sum(v[0]>0 for v in dense),sum(v[0]>=100 for v in dense)])
write('fish_summary','strand first_stage last_stage tracks any1 over99_1 full1 any9 over99_9 full9 later1_any later1_over99 A1_given_later1_over99 A1_over99_given_later1_over99',binned)
