import csv,subprocess as sp,gzip,json,hashlib,concurrent.futures
starts={'with':2584611,'without':2609183}
def fetch(url):
 return sp.check_output(['curl','-fsSL','--retry','2',url])
def run(t):
 i,h,r=t
 sample='GSM67108'+str(i)
 url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6710nnn/{sample}/suppl/{sample}_ZIP13K2_NGN2_{h}h_WT_{r}_peaks.narrowPeak.gz'
 buf=fetch(url)
 lines=gzip.decompress(buf).decode().splitlines()
 rows=[]
 for chrom in ['chrX','chrY']:
  regions=[(int(x[1]),int(x[2])) for x in map(str.split,lines) if x[0]==chrom]
  for model,p in starts.items():
   hits=sorted((max(a+1-p,p-b,0),a,b) for a,b in regions)
   rows.append([sample,h,r,chrom,model,p,len(lines),len(regions),sum(x<=1000 for x,a,b in hits),sum(x<=5000 for x,a,b in hits),*(hits[0] if hits else ['','','']),hashlib.sha256(buf).hexdigest(),url])
 return rows
with concurrent.futures.ThreadPoolExecutor(4) as pool:
 data=list(pool.map(run,[(56,24,1),(57,24,2),(64,48,1),(65,48,2)]))
with open('binding.csv','w') as f:
 w=csv.writer(f);w.writerow('sample hour replicate chrom model start_1based peaks chromosome_peaks within1kb within5kb nearest_distance peak_start0 peak_end sha256 source'.split())
 for rows in data:w.writerows(rows)
url='https://api.genome.ucsc.edu/getData/track?genome=hg38;track=encodeCcreCombined;chrom=chrX;start=2583000;end=2610500'
with open('elements.csv','w') as f:
 w=csv.writer(f);w.writerow('model start_1based element class start0 end distance'.split())
 for x in json.loads(fetch(url))['encodeCcreCombined']:
  for model,p in starts.items():
   a,b=x['chromStart'],x['chromEnd'];dist=max(a+1-p,p-b,0)
   if dist<=1000:w.writerow([model,p,x['name'],x['ccre'],a,b,dist])
