"""Can the published RATE-seq tables address the two LINC03112 starts?"""
import csv,gzip,sys,hashlib
from pathlib import Path
from collections import Counter

work=Path(sys.argv[1])
rows=[]
ids={'LINC03112','ENSG00000289007','ENSG00000289007_PAR_Y','101928092','LOC101928092'}
assert '2566030\t2567292' in Path('../longreads/locus.gtf').read_text()
for study in ('GSE212990','GSE191168'):
    for name in ['SS_and_TR_genes','counts_genes','SS_and_TR_pA_sites','counts_pA_sites']:
        file=work/f'{study}_{name}.csv.gz'
        tally=Counter()
        with gzip.open(file,'rt') as f:
            reader=csv.reader(f)
            header=next(reader)
            assert header[0]=='gene'
            visits=name.endswith('pA_sites')
            if visits:
                assert header[1:6]==['chr','strand','quant_region_start','quant_region_end','site_type']
            for fields in reader:
                assert len(fields)==len(header)
                gene=fields[0].split('.')[0].upper()
                tally['rows']+=1
                if gene in ids:
                    tally['hits']+=1
                if gene in {'GAPDH','XG'}:
                    tally[gene]+=1
                    if name=='SS_and_TR_genes' and gene=='GAPDH':
                        vals=[float(v) for key,v in zip(header,fields) if key.endswith('_WT_TR_mean')]
                        assert len(vals)==(1 if study=='GSE191168' else 2) and min(vals)>0
                if not visits or fields[1] not in ('chrX','chrY'):
                    continue
                start,end=map(int,fields[3:5])
                # Include both endpoints. The first model ends two bases inside this union.
                if start<=2567292 and end>=2566028:
                    tally['terminal']+=1
                if start<=2609292 and end>=2566022:
                    tally['locus']+=1
                    assert fields[:6]==['NA','chrY','-','2576063','2576094','intergenic']
        rows.append([study,name,tally['rows'],tally['hits'],tally['terminal'] if visits else '',
                     tally['locus'] if visits else '',tally['GAPDH'],tally['XG']])
with open('rates.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('study table rows gene_hits terminal_hits locus_hits GAPDH_rows XG_rows'.split())
    w.writerows(rows)
