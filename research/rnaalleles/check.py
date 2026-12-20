"""Count matching fragments in the six RNA libraries. Do not call genotypes."""
from pathlib import Path
from collections import Counter
import csv,sys
sys.path.insert(0,'../../rna-pairs')
from fields import windows,words,rc,sub
folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../../rna-pairs')
keys={s for tag,s in words()}
runs=['SRR56809'+str(i) for i in (15,16,19,20,23,24)]
reads=[l.split()[2] for run in runs for l in (folder/(run+'.hits')).read_text().splitlines()]
assert all(len(r)==51 and keys.intersection(windows(r,21)) for r in reads)
print('candidate reads',len(reads))
ids={r['id'] for r in csv.DictReader(open('../natural/phenotypes.csv'))}
variants=[v for v in csv.DictReader(open('../natural/variants.csv')) if v['id'] in ids and v['filter']=='PASS']
assert len(variants)==5
def write(name,columns,data):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(columns.split());w.writerows(data)
results=[]
for flank in [10,8,12]:
    for v in variants:
        x=int(v['position']);ref,alt=v['ref'],v['alt']
        context=sub(x-flank,x+flank)
        assert context[flank]==ref
        c=Counter()
        for r in reads:
            hits=[]
            for orientation,s in [('sense',rc(r)),('opposite',r)]:
                for j in range(flank,len(s)-flank):
                    if s[j-flank:j]==context[:flank] and s[j+1:j+1+flank]==context[flank+1:]:
                        hits.append((orientation,s,j))
            if len(hits)!=1:continue
            strand,s,j=hits[0]
            base=s[j]
            if strand!='sense':c['opposite']+=1;continue
            if base==ref:
                c['ref']+=1
                if keys.intersection(windows(s[:j]+alt+s[j+1:],21)):c['retained']+=1
            elif base==alt:c['alt']+=1
            else:c['other']+=1
        results.append([v['id'],ref,alt,flank,*[c[k] for k in ('ref','alt','other','retained','opposite')]])
write('counts','id ref alt flank reference alternate other reference_retained_if_changed opposite',results)
