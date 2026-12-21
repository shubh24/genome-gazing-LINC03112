"""Verify MXI1 against the original ENCODE experiment and cross-check all three starts."""
from inputs import *
root=Path(sys.argv[1])
get(root/'mx.json','https://www.encodeproject.org/experiments/ENCSR934NHU/?format=json')
exp=json.loads((root/'mx.json').read_text())
assert exp['target']['label']=='MXI1' and exp['target']['organism']['scientific_name']=='Homo sapiens'
assert exp['biosample_summary']=='Homo sapiens neural cell originated from H1'
assert exp['assay_title']=='TF ChIP-seq' and exp['replication_type']=='isogenic'
reps=sorted((r['biological_replicate_number'],r['technical_replicate_number']) for r in exp['replicates'])
assert reps==[(1,1),(1,2),(2,1)]
peaks={p['accession']:p for p in exp['files']}
starts={r['label']:int(r['marked_base']) for r in rows('../synthesis/peaks.csv')}
data=[]
for code in ['ENCFF255WJM','ENCFF356AAX','ENCFF555EZX','ENCFF141DDF','ENCFF582HSP']:
    rec=peaks[code]
    assert rec['assembly']=='GRCh38' and rec['status']=='released' and rec['file_format_type']=='narrowPeak'
    path=root/(code+'.bed.gz')
    get(path,rec['cloud_metadata']['url'])
    assert hashlib.md5(path.read_bytes()).hexdigest()==rec['md5sum']
    bychrom={'chrX':[],'chrY':[]}
    with gzip.open(path,'rt') as src:
        for n,r in enumerate(csv.reader(src,delimiter='\t'),1):
            c=r[0]
            if c in bychrom:
                s,e=int(r[1]),int(r[2])
                summit=s+int(r[9])+1 if int(r[9])>=0 else None
                bychrom[c].append((s,e,summit))
    for label,pos in starts.items():
        for ch,z in bychrom.items():
            nearest=sorted((max(0,start+1-pos,pos-end),start,end,summit) for start,end,summit in z)
            distance,a,b,summit=nearest[0] if nearest else ('','','','')
            summit_dist=abs(summit-pos) if summit else ''
            data.append([code,rec['md5sum'],rec['output_type'],'+'.join(map(str,rec['biological_replicates'])),n,ch,len(z),
                         label,pos,sum(d<=500 for d,*_ in nearest),distance,a,b,summit,summit_dist])
save('binding','file md5 output biological_repeats peaks chromosome chromosome_peaks site start1 within500 nearest_distance peak_start0 peak_end summit1 summit_distance',data)
