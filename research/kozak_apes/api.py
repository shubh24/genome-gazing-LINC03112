"""Retrieve DNA intervals for independent checks and for missing GenArk ranges."""
from fetch import panel,folder,meta
import csv,hashlib
import json,concurrent.futures,sys,subprocess
def get(acc,chrom,seqname,lo,hi):
    path=folder/f'{acc}.{chrom}.{lo}.dna'
    if path.exists():return
    base='https://api.genome.ucsc.edu/getData/sequence'
    url=base+f'?genome={acc};chrom={seqname};start={lo};end={hi}'
    data=json.loads(subprocess.check_output(['curl','--compressed','-fsSL','--max-time','35','--retry','1',url]))
    assert data['genome']==acc and data['chrom']==seqname and data['start']==lo and len(data['dna'])==hi-lo
    path.write_text(data['dna'].upper())
    print('ok',acc,chrom,seqname,lo,hi,flush=True)
def jobs():
    for row in panel:
        acc=row['accession']
        for chrom,name in meta(row).items():
            if chrom=='X':
                yield acc,chrom,name,0,6000000
                if acc in ['GCF_029281585.2','GCF_028878055.3','GCF_043159975.1','GCF_047675955.1','GCF_008728515.1','GCF_048565385.1','GCF_002776525.5']:yield acc,chrom,name,5990000,20000000
            if chrom=='Scaffold4':yield acc,chrom,name,29540000,29560000
            if chrom=='Scaffold7':yield acc,chrom,name,2614000,2634000
            if chrom=='Scaffold708':yield acc,chrom,name,506000,526000
            if chrom=='LG06':yield acc,chrom,name,10000000,10100000
            if chrom=='ctg302':yield acc,chrom,name,190000,270000
            if chrom=='tarseq286':yield acc,chrom,name,6880000,6970000
            if chrom=='Y' and row['group']=='ape':yield acc,chrom,name,0,6000000
            if chrom=='Y' and row['group']=='ape':
                end={'GCF_028858775.2':36447292,'GCF_029289425.2':46954668,'GCF_029281585.2':67405748,'GCF_028878055.3':29938336}.get(acc)
                if end:yield acc,chrom,name,end-20000000,end

def manifest():
    with open('intervals.csv') as f:
        for r in csv.DictReader(f):
            yield (r['accession'],r['chrom'],r['sequence'],int(r['start0']),int(r['end'])),r['sha256']

def work(entry):
    job,digest=entry
    get(*job)
    acc,chrom,name,lo,hi=job
    path=folder/f'{acc}.{chrom}.{lo}.dna'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==digest,path

if __name__=='__main__':
    entries=list(manifest())
    if '--verify-aliases' in sys.argv:
        assert set(jobs())=={job for job,digest in entries}
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        list(pool.map(work,entries))
