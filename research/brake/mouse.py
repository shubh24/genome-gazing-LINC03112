import gzip,subprocess,csv,hashlib
geo='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222464&targ=self&form=text&view=full'
def download(url):return subprocess.check_output(['curl','-fsSL','--retry','2',url])
with open('mouse.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow('url rows Linc03112 Dhrsx Rnf2 Kdm2b sha256'.split())
 for l in download(geo).decode().splitlines():
  if not l.startswith('!Series_supplementary_file'):continue
  url=l.split(' = ')[1].replace('ftp:','https:')
  blob=download(url)
  lines=gzip.decompress(blob).decode(errors='replace').splitlines()
  h=lines[0].split('\t')
  col=h.index('gene_name') if 'gene_name' in h else h.index('gene_short_name')
  names=[l.split('\t')[col].lower() for l in lines[1:] if l.strip()]
  w.writerow([url,len(names),*[names.count(k) for k in ['linc03112','dhrsx','rnf2','kdm2b']],hashlib.sha256(blob).hexdigest()])
