"""RNA context for the HeLa study. RNA and protein samples are independent."""
from pathlib import Path
import sys,subprocess,csv,hashlib,gzip,time,concurrent.futures as cf,re
import pyBigWig
d=Path(sys.argv[1])
d.mkdir(exist_ok=True,parents=True)
def fetch(name,url):
 p=d/name
 if not p.exists():subprocess.run(['curl','-fsSL','--retry','4',url,'-o',str(p)],check=True)
 print(name,hashlib.sha256(p.read_bytes()).hexdigest())
 return p
study=fetch('study','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175677&targ=all&form=text&view=full')
table=fetch('table.gz','https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/GSE175nnn/GSE175677_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz')
genes={'101928092':'LINC03112','100507043':'TUNAR','488':'ATP2A2','6045':'RNF2','6015':'RING1'}
with gzip.open(table,'rt') as f:
 data={genes[r['GeneID']]:r for r in csv.DictReader(f,delimiter='\t') if r['GeneID'] in genes}
assert len(data)==5
samples=study.read_text().split('^SAMPLE = ')[1:]
assert len(samples)==12
# Positions from the hg38 to hg19 mapping in ../ringpair/tracks.py
def measure(sample):
 gsm=sample.splitlines()[0]
 assert 'Genome_build: hg19' in sample and 'cell line: HeLa' in sample
 name=re.search(r'!Sample_title = (.+)',sample)[1]
 url=re.search(r'!Sample_supplementary_file_1 = (.+\.bw)',sample)[1].replace('ftp://','https://')
 row=dict(gsm=gsm,title=name,**{k:r[gsm] for k,r in data.items()})
 for attempt in range(5):
  try:
   with pyBigWig.open(url) as f:
    assert f.chroms('chrX')==155270560
    for key,a,b in [('target',2584026,2584154),('first',2583844,2584611),('shared',2566030,2567292)]:
     # Report X and Y separately. Missing bases count as zero.
     for chrom,shift in [('chrX',81959),('chrY',131959)]:
      vals=f.values(chrom,a-1-shift,b-shift)
      assert len(vals)==b-a+1
      row[key+chrom[-1]]=round(sum(v for v in vals if v==v)/len(vals),6)
      row[key+chrom[-1]+'_positions']=sum(v>0 for v in vals)
   break
  except RuntimeError:
   if attempt==4:raise
   time.sleep(attempt+1)
 row['url']=url
 print(gsm,name,row['targetX'],row['targetY'],row['sharedX'],flush=True)
 return row
with cf.ThreadPoolExecutor(3) as pool: rows=list(pool.map(measure,samples))
with open('hela.csv','w',newline='') as f:
 w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
 w.writeheader()
 w.writerows(rows)
