"""Per-base audit of 25 RNA libraries. Run from this folder."""
import csv,json,statistics
from pathlib import Path
labels=['BCOR shRNA','Control','Ring1/RNF2 shRNA','Control2']
conditions=[(t,i) for t in labels for i in (1,2)]+[('H1',1),('KDM2B KO',1),('KDM2B KO',2)]+[(t,i) for t in ('RNF2-R','BCOR-R') for i in range(7)]
with open('profiles.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('run group day_or_replicate X_sum Y_sum covered129 low median high A first43 middle43 last43 exon768 before457 after182 shared1263 A_over_shared'.split())
    for n,(group,i) in enumerate(conditions,6144781):
        run='SRR'+str(n)
        data=json.loads(Path('../brake/coverage',run+'.json').read_text())
        def bases(chrom,left,right):
            # GRCh38 positions are inclusive here. Return transcript order.
            values={}
            for a,b,v in data[chrom]:
                for k in range(max(a+1,left),min(b,right)+1):
                    assert k not in values
                    values[k]=int(v)
            return [values.get(k,0) for k in range(right,left-1,-1)]
        def both(left,right):
            return list(map(sum,zip(*(bases(c,left,right) for c in ('chrX','chrY')))))
        first=both(2583844,2584611)
        shared=both(2566030,2567292)
        a=first[457:586]
        assert len(a)==129 and a==both(2584026,2584154)
        raw=[sum(bases(c,2584026,2584154)) for c in ('chrX','chrY')]
        norm=lambda r:statistics.mean(r)*1e9/data['total']
        measures=[a,a[:43],a[43:86],a[86:],first,first[:457],first[586:],shared]
        w.writerow([run,group,i,*raw,sum(v>0 for v in a),min(a),statistics.median(a),max(a),*[round(norm(s),4) for s in measures],round(norm(a)/norm(shared),4)])
