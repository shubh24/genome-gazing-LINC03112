import csv,time,json,pyBigWig,concurrent.futures,sys
from pathlib import Path
def url(study,r):
 return f'https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra/base_sums/{study[-2:]}/{study}/{r[-2:]}/sra.base_sums.{study}_{r}.ALL.bw'
def get(row):
 s,r=row['study'],row['run'];p=Path('coverage',r+'.json')
 if p.exists() and p.stat().st_size>0:return
 for i in range(3):
  try:
   with pyBigWig.open(url(s,r)) as f:
    assert f.chroms('chrX')==156040895
    d=dict(url=url(s,r),total=f.header()['sumData'])
    for chrom in ['chrX','chrY']:
     d[chrom]=f.intervals(chrom,2565800,2609400) or []
    q=p.with_suffix(".temp");q.write_text(json.dumps(d));q.replace(p);print(r,len(d['chrX']),len(d['chrY']),flush=True);return
  except Exception as e:print('retry',r,str(e),flush=True);time.sleep(3)
 raise RuntimeError(r)
if __name__=='__main__':
 rows=[r for r in csv.DictReader(open('screen.tsv'),delimiter='\t') if r['study'] in sys.argv[1:]]
 with concurrent.futures.ProcessPoolExecutor(6) as pool:list(pool.map(get,rows))
