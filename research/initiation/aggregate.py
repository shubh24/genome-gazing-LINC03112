"""Aggregate by treatment after all six runs pass."""
import csv
from collections import Counter
def read(s):
    with open(s+'.csv') as f:return list(csv.DictReader(f))
def save(s,h,rows):
    with open(s+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(h.split());w.writerows(rows)
files=read('files')
assert len(files)==6
arms={x['run']:x['arm'] for x in files}
library={g:sum(int(r['reads']) for r in files if r['arm']==g) for g in set(arms.values())}
windows=read('windows')
quant=[]
for t in ('main','expanded','anchor'):
    for b in ('A','B','upstream'):
        d={}
        for g in ('solvent','treated'):
            group=[r for r in windows if r['range']==t and r['start']==b and arms[r['run']]==g]
            assert len(group)==3
            n=sum(int(x['near']) for x in group)
            rest=sum(int(x[k]) for k in ('left_flank','right_flank') for x in group)
            count=sum(int(x['near'])>0 for x in group)
            unique=set()
            for r in read('positions' if t!='anchor' else 'anchor_positions'):
                if arms[r['run']]!=g:continue
                base={'A':0,'B':-106,'upstream':-339}[b]
                if t=='anchor':
                    if abs(int(r['left'])+12-base)<=2:unique.add((r['left'],))
                elif int(r['length']) in (range(27,31) if t=='main' else range(24,36)) and abs(int(r['estimated_site'])-base)<=2:
                    unique.add((r['left'],r['length']))
            d[g]=n,rest,count,len(unique),n*1e8/library[g]
        n,rest,count,distinct,freq=d['treated']
        positive=count>=2 and distinct>=2 and 4*n>2*rest and freq>2*d['solvent'][-1]
        rows=[t,b]
        for g in ('solvent','treated'):
            rows.extend([*d[g][:-1],round(d[g][-1],4)])
        quant.append(rows+[int(positive)])
save('calls','range start '+' '.join(g+'_'+c for g in ('solvent','treated') for c in ('reads','nearby','samples','boundaries','per100M'))+' meets_thresholds',quant)
print(library, sum(library.values()))
for t in ('main','expanded'):
    for g in ('solvent','treated'):
        for drop in (0,1):
            take=[r for r in read('frames') if int(r['collapsed'])==drop and r['range']==t and arms[r['run']]==g]
            print(t,g,drop,*[sum(int(x[k]) for x in take) for k in ('A','B','other','total')])
