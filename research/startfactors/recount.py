"""Raw base-depth check on the same four MXI1 treatment and control runs."""
from inputs import *
import pyBigWig
from collections import defaultdict

root=Path(sys.argv[1])
studies=['ENCSR631RKH','ENCSR401RKW','ENCSR608CVU']
out=[]
for code in studies:
    exp=json.loads((root/('kd.json' if code==studies[0] else code+'.json')).read_text())
    runs={x['biological_replicates'][0]:y.split(':')[1] for x in exp['files'] if x['file_format']=='fastq'
          for y in x['dbxrefs'] if y.startswith('SRA:SRR')}
    for rep,run in sorted(runs.items()):
        p=root/(run+'.tsv')
        get(p,f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=run_accession,study_accession,secondary_study_accession&format=tsv')
        info=list(csv.DictReader(p.open(),delimiter='\t'))
        assert len(info)==1 and info[0]['run_accession']==run
        study=info[0]['secondary_study_accession']
        url=f'https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra/base_sums/{study[-2:]}/{study}/{run[-2:]}/sra.base_sums.{study}_{run}.ALL.bw'
        totals=defaultdict(int)
        with pyBigWig.open(url) as bw:
            assert bw.chroms('chrX')==156040895
            n=bw.header()['sumData']
            for ch in ('chrX','chrY'):
                for a,b,val in bw.intervals(ch,2566028,2584611) or []:
                    assert val==int(val)
                    for label,x,y in [('A',2584025,2584154),('shared',2566028,2567292),('after',2583856,2584025)]:
                        totals[label]+=max(0,min(b,y)-max(a,x))*int(val)
        out.append([code,rep,run,study,int(n),totals['A'],totals['shared'],totals['after'],round(totals['A']/129,4)])
        print(*out[-1],flush=True)
save('depth','experiment repeat run study aligned_bases A_bases shared_bases after_bases A_average',out)
