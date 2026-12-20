import csv,json,collections
from pathlib import Path
from stream import target
rows=[]
for meta in json.load(open('files.json')):
 n=meta['fileName']
 if not n.endswith('.mzXML'):continue
 a=json.load(open(n+'.ranges'));idx=json.load(open(n+'.idx'));last=a['prefix_scans']
 for i,j,ms2,sha in a['checks']:
  assert last+1==i and j>=i and 0<ms2<=j-i+1 and len(sha)==64
  last=j
 assert last==len(idx)-1==a['n']
 nums=[]
 for l in open(n+'.jsonl'):
  k,z,m,cands,raw=json.loads(l)
  assert list(target(m,z))==list(map(tuple,cands))
  nums.append(k)
 assert nums==sorted(set(nums)) and nums[-1]<=last and len(nums)==a['hits']
 rows.append([n,meta['fileSizeBytes'],last,a['prefix_scans'],len(nums)])
assert len(rows)==12
with open('audit.csv','w') as out:
 w=csv.writer(out);w.writerow(['file','source_bytes','all_level_scans','prefix_scans','candidate_scans']);w.writerows(rows)
print('totals',list(map(sum,list(zip(*rows))[1:])))
