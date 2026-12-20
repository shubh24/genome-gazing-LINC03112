import csv,sys,tempfile,os,concurrent.futures,json
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'neural'))
from parallel import get
regions=dict(recipe=(2584025,2584154),shared=(2566028,2567292),alternate=(2609105,2609183),intron=(2583504,2583633),upstream=(2584700,2584829))
data=[{'study':'SRP109126','run':r['run_accession'],'sample':r['sample_title']} for r in csv.DictReader(open('../../human71/SRP109126.tsv'),delimiter='\t') if r['sample_title'].split('_')[1] in ('cyto','nuc')]
def collect(r):
 try:get(r)
 except Exception:return [r['sample'],r['run'],'missing']+['']*len(regions)
 d=json.load(open('coverage/'+r['run']+'.json'))
 return [r['sample'],r['run'],d['total']]+[round(1e9*sum(max(0,min(v,b)-max(u,a))*c for ch in ('chrX','chrY') for a,b,c in d[ch])/((v-u)*d['total']),5) for u,v in regions.values()]
with tempfile.TemporaryDirectory() as temp:
 os.chdir(temp)
 os.mkdir('coverage')
 with concurrent.futures.ThreadPoolExecutor(6) as pool:
  rows=list(pool.map(collect,data))
 os.chdir(root)
assert len(rows)==16
with open('region.csv','w') as f:
 w=csv.writer(f);w.writerow(['sample','run','total',*regions]);w.writerows(sorted(rows))
