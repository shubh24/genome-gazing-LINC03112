"""Map cluster source IDs to ENCODE experiments. Coordinates in output are BED."""
import csv,subprocess,json,gzip,collections
def fetch(url):
    return subprocess.check_output(['curl','-fsSL','--retry','2',url])
track='encRegTfbsClustered'
def meta(k):
    url='https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/'+track+k+'.txt.gz'
    return [x.split('\t') for x in gzip.decompress(fetch(url)).decode().splitlines()]
sources={x[0]:x[2] for x in meta('Sources')}
inputs={(x[1],x[2]):x for x in meta('Inputs')}
results=[]
for model,p in [('with',2584611),('without',2609183)]:
    url=f'https://api.genome.ucsc.edu/getData/track?genome=hg38;track={track};chrom=chrX;start={p-1001};end={p+1000}'
    for r in json.loads(fetch(url))[track]:
        a,b=r['chromStart'],r['chromEnd']
        dist=max(a+1-p,p-b,0)
        assert dist<=1000
        for k in r['sourceIds'].rstrip(',').split(','):
            protein=r['name']
            row=inputs[sources[k],protein]
            results.append([model,p,a,b,dist,protein,row[4],row[5],row[0].removeprefix('encTfChipPk')])
    subset=[x for x in results if x[0]==model]
    print(model,len(subset),len(set(x[5] for x in subset)),collections.Counter(x[6] for x in subset))
with open('clusters.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('model start1 cluster_start0 cluster_end distance protein sample experiment file'.split())
    w.writerows(sorted(results))
from concurrent.futures import ThreadPoolExecutor
samples={'neural_cell','neural_progenitor_cell','bipolar_neuron','H1-hESC'}
queries=sorted(set((m,p,x,s,e,t) for m,p,a,b,d,x,s,e,t in results if s in samples))
def lookup(q):
    m,p,x,s,e,t=q
    track='encTfChipPk'+t
    url=f'https://api.genome.ucsc.edu/getData/track?genome=hg38;track={track};chrom=chrX;start={p-1001};end={p+1000}'
    peaks=json.loads(fetch(url))[track] or []
    return [[*q,r['chromStart'],r['chromEnd'],max(r['chromStart']+1-p,p-r['chromEnd'],0)] for r in peaks]
with ThreadPoolExecutor(5) as executor,open('peaks.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('model start1 protein sample experiment file peak_start0 peak_end distance'.split())
    for hits in executor.map(lookup,queries):
        w.writerows(sorted(set(map(tuple,hits))))
