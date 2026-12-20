"""Study-level peak overlap and descriptive ratios in controls."""
import csv,subprocess,gzip,hashlib,statistics
starts={'with':2584611,'without':2609183}
with open('../longreads/models.csv') as f:
    models=list(csv.DictReader(f))
assert all(x['within_CAGE_peak']=='true' for x in models) and len(models)==2
with open('access.csv','w') as f:
    w=csv.writer(f)
    w.writerow('stage model position peak_start peak_end width mean_control sha256'.split())
    for stage in ('iPSC','iN'):
        url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135131/suppl/GSE135131_ATAC_{stage}.txt.gz'
        data=subprocess.check_output(['curl','-fsSL','--retry','2',url])
        rows=[x for x in csv.DictReader(gzip.decompress(data).decode().splitlines(),delimiter='\t') if x['seqnames']=='chrX']
        vectors={}
        widths={}
        for model,p in starts.items():
            x,=[r for r in rows if int(r['start'])<=p<=int(r['end'])]
            widths[model]=int(x['width'])
            assert widths[model]==int(x['end'])-int(x['start'])+1
            vectors[model]=[float(x[k]) for k in ('CONTROL1.2','CONTROL2.2','CONTROL3.1')]
            w.writerow([stage,model,p,x['start'],x['end'],x['width'],round(statistics.mean(vectors[model]),3),hashlib.sha256(data).hexdigest()])
        ratios=[a/b for a,b in zip(vectors['with'],vectors['without'])]
        print(stage,'ratios',ratios,'per base',[x*widths['without']/widths['with'] for x in ratios])
