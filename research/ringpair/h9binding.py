"""Check whether the shared X/Y sequence is measurable in the authors' filtered data."""
import csv,gzip,hashlib,pyBigWig,concurrent.futures as cf
from tracks import fetch,cache
g='GSE252485'
txt=fetch(g,'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+g+'&targ=self&form=text&view=full').read_text()
urls=[l.split(' = ')[1].replace('ftp:','https:') for l in txt.splitlines() if l.startswith('!Series_supplementary_file')]
bed=fetch('peaks.gz',next(s for s in urls if s.endswith('.bed.gz')))
with gzip.open(bed,'rt') as f:peaks=[l.split()[:3] for l in f]
x=[(int(a),int(b)) for ch,a,b in peaks if ch=='chrX']
print('BED SHA256',hashlib.sha256(bed.read_bytes()).hexdigest(),len(peaks),len(x),min(x))
windows={'first_start':(2584360,2584861),'other_start':(2608932,2609433),'target':(2584025,2584154),
         'locus':(2566027,2609183),'boundary_left':(2770000,2780000),'boundary_right':(2782000,2792000),
         'X_peak':min(x)}
def check(url):
    with pyBigWig.open(url) as f:
        assert f.chroms('chrX')==156040895
        info={'track':url.split('/')[-1]}
        for k,(a,b) in windows.items():
            raw=f.intervals('chrX',a,b) or []
            info[k]=round(sum(max(0,min(b,v)-max(a,u))*h for u,v,h in raw)/(b-a),8)
        info['source']=url
        print(list(info.values())[:-1],flush=True)
        return info
if __name__=='__main__':
    with cf.ProcessPoolExecutor(3) as pool:
        rows=list(pool.map(check,[u for u in urls if u.endswith('.bw')]))
    with open('h9_binding.csv','w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
