"""E116. Download the public 48 h tracks and the authors' assembly index."""
import concurrent.futures as cf
import csv,hashlib,subprocess,sys
from pathlib import Path
BASE="https://data.giraldezlab.org/pub/"
SRC={'studies.xz':BASE+'ribosome_profiling/rpf_mrna_giraldez_publications_ensembl104_v9.csv.xz',
     'sizes':BASE+'annots/danrer_genome_all_ensembl_grcz11_chrom_length.tab',
     'notebook':"https://raw.githubusercontent.com/vejnar/notebooks/main/ribosome_profiling/ribo_orf_plot.ipynb"}
for name in ['rpf_48h','mrna_r0_48h']:
    for strand in ['plus','minus']:
        SRC[name+'_'+strand+'.lz4']=BASE+'ribosome_profiling/genomic_profiles/'+name+'_genome_'+strand+'_profiles_grcz11_v9.bin.lz4'

def fetch(k):
    out=folder/k
    if not out.exists():
        tmp=out.with_suffix('.part')
        subprocess.run(['curl','-fsSL','--retry','2','--max-time','220','--max-filesize','600000000','--user-agent','Mozilla/5.0 (compatible; LINC03112 research)',SRC[k],'-o',str(tmp)],check=True)
        tmp.replace(out)
    print(k,out.stat().st_size,flush=True)
    with out.open('rb') as h:
        return k,SRC[k],out.stat().st_size,hashlib.file_digest(h,'sha256').hexdigest()

if __name__=='__main__':
    folder=Path(sys.argv[1])
    folder.mkdir(exist_ok=True)
    with cf.ThreadPoolExecutor(max_workers=3) as pool:
        records=list(pool.map(fetch,SRC))
    with open('g11_sources.csv','w') as out:
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow(['file','source','bytes','sha256'])
        writer.writerows(records)
