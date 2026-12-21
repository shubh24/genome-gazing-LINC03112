"""Check a public non-neural reduction of MXI1 using both ENCODE control series."""
from inputs import *
import pyBigWig
from collections import defaultdict

root=Path(sys.argv[1])
with gzip.open(root/'mane.gz','rt') as f:
    mxid=next(r['Ensembl_Gene'].split('.')[0] for r in csv.DictReader(f,delimiter='\t') if r['symbol']=='MXI1')
print('Reference',mxid,flush=True)
ids=['ENCSR631RKH','ENCSR401RKW','ENCSR608CVU']
regions={'A':(2584025,2584154),'shared':(2566028,2567292),'after':(2583856,2584025),'long_first':(2583843,2584611),
         'other_first':(2609105,2609183),'MXI1_start':(110207604,110207704)}
files=[]
numbers=[]
for j,code in enumerate(ids):
    path=root/('kd.json' if j==0 else code+'.json')
    get(path,'https://www.encodeproject.org/experiments/'+code+'/?format=json')
    exp=json.loads(path.read_text())
    assert exp['status']=='released' and exp['accession']==code and 'K562' in exp['description']
    if j==0:
        assert {i['accession'] for i in exp['possible_controls']}==set(ids[1:])
        assert 'MXI1' in exp['description']
    else:
        assert 'against no target' in exp['description']
    source=defaultdict(dict)
    for rec in exp['files']:
        if rec.get('assembly')!='GRCh38' or rec.get('genome_annotation')!='V29' or rec.get('status')!='released':continue
        types={'gene quantifications':'gene','signal of all reads':'all','signal of unique reads':'unique'}
        if rec['output_type'] not in types:continue
        rep,=rec['biological_replicates']
        kind=types[rec['output_type']]
        assert kind not in source[rep]
        source[rep][kind]=rec
        files.append([code,rep,kind,rec['accession'],rec['md5sum']])
    for rep,subset in sorted(source.items()):
        assert len(subset)==3
        genome=subset['gene']
        path=root/(genome['accession']+'.tsv')
        get(path,genome['cloud_metadata']['url'])
        assert hashlib.md5(path.read_bytes()).hexdigest()==genome['md5sum']
        with open(path) as f:
            vals=[float(r['TPM']) for r in csv.DictReader(f,delimiter='\t') if r['gene_id'].split('.')[0]==mxid]
        assert len(vals)==1
        for typ in ('all','unique'):
            rec=subset[typ]
            total=defaultdict(float)
            with pyBigWig.open(rec['cloud_metadata']['url']) as bw:
                assert bw.chroms('chrX')==156040895
                for ch in ['chrX','chrY','chr10']:
                    if ch=='chr10':start,end=regions['MXI1_start']
                    else:start,end=2566028,2609183
                    for a,b,val in bw.intervals(ch,start,end) or []:
                        for name,(x,y) in regions.items():
                            if (ch=='chr10')==(name=='MXI1_start'):
                                total[name]+=max(0,min(b,y)-max(a,x))*val/(y-x)
            row=[code,rep,'siMXI1' if not j else 'control',typ,vals[0],*[round(total[k],5) for k in regions]]
            numbers.append(row)
            print(*row,flush=True)
save('knockdown','experiment repeat treatment track MXI1_TPM '+' '.join(regions),numbers)
save('sources','experiment repeat track file ENCODE_md5',sorted(files))
