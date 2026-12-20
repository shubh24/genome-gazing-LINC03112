"""Independent check of published positive controls. No RNA archives needed."""
from statistics import mean
import csv,hashlib,gzip,io,subprocess
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222464/suppl/GSE222464_'
sheets={'Hippocampus':'P0-Hippocampus_RNA-seq_FPKM','Neurosphere':'P0-Neurosphere_RNA-seq_FPKM','Cortex':'P0_Ctx_Kdm2b_gene_fpkm'}
genes=['Lef1','Sfrp2','Wnt7b','Wnt3','Wnt10a','Pax6','Neurog2','Eomes','Kdm2b','Rnf2','Dhrsx','Linc03112']
with open('controls.csv','w',newline='') as f,open('tables.csv','w',newline='') as g:
 w=csv.writer(f,lineterminator='\n');w.writerow('tissue gene ctrl_fpkm mutant_fpkm ctrl_mean mutant_mean ratio'.split())
 h=csv.writer(g,lineterminator='\n');h.writerow('tissue source sha256'.split())
 for k,s in sheets.items():
  url=base+s+'.txt.gz'
  blob=subprocess.check_output(['curl','-fsSL','--retry','3',url])
  h.writerow([k,url,hashlib.sha256(blob).hexdigest()])
  rd=csv.DictReader(io.StringIO(gzip.decompress(blob).decode()),delimiter='\t')
  ids=[x for x in rd.fieldnames if 'Ctrl' in x];ko=[x for x in rd.fieldnames if 'cKO' in x]
  assert len(ids)==len(ko)==(3 if k=='Hippocampus' else 2),rd.fieldnames
  data=list(rd)
  for gene in genes:
   hits=[r for r in data if r.get('gene_name',r.get('gene_short_name'))==gene]
   if len(hits)!=1:
    w.writerow([k,gene,'missing' if not hits else 'nonunique','','','','']);continue
   a,b=([float(hits[0][x]) for x in cols] for cols in (ids,ko))
   w.writerow([k,gene,' '.join(map(str,a)),' '.join(map(str,b)),round(mean(a),6),round(mean(b),6),round(mean(b)/mean(a),4) if sum(a)>0 else ''])
