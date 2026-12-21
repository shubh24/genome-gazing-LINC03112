"""E108. Pair gene TPM with coverage over A in matching samples."""
import csv
import gzip
import hashlib
import math
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

PUMPS = {'488':'ATP2A2','490':'ATP2B1','491':'ATP2B2','492':'ATP2B3','493':'ATP2B4'}
GENES = {**PUMPS,'101928092':'LINC03112'}
STAGES = ('iPSC','NPC','Neuron')
PAIRS = [(0,2),(0,1),(1,2)]

def write(name,header,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)

def log(x):return math.log2(1+x)
def delta(a,b):return [log(y)-log(x) for x,y in zip(a,b)]
def up(a,b):return sum(y>x for x,y in zip(a,b))

def main(w,c):
    tpm=w/'tpm.gz'
    with open(tpm,'rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()=='408d2e5220afcf1cf987a841413c4bf0249f40e61495b705fdeff617790cd8ac'
    with open(w/'aliases.tsv') as f:
        aliases={r['run_accession']:r['sample_alias'] for r in csv.DictReader(f,delimiter='\t')}
    with open(c) as f:
        runs=[r for r in csv.DictReader(f) if r['study']=='SRP056822']
    assert len({aliases[r['run']] for r in runs})==len(runs)==63
    units=sorted({r['unit'] for r in runs})
    assert len(units)==12
    grouped=defaultdict(list)
    for r in runs:grouped[r['stage'],r['unit']].append(r)
    assert len(grouped)==36 and all(sum(r['stage']==t for r in runs)==21 for t in STAGES)
    assert all(len({len(grouped[t,d]) for t in STAGES})==1 for d in units)
    def region(stage,donor,name,length):
        selected=grouped[stage,donor]
        return 1e9*sum(float(r[name]) for r in selected)/length/sum(float(r['total']) for r in selected)
    measures={name:[[region(t,d,name,n) for d in units] for t in STAGES]
              for name,n in [('recipe',129),('shared',1264)]}
    allgenes={}
    with gzip.open(tpm,'rt') as f:
        data=csv.reader(f,delimiter='\t')
        columns=next(data)
        assert columns[0]=='GeneID'
        groups=[[[columns.index(aliases[r['run']]) for r in grouped[t,d]] for d in units] for t in STAGES]
        for r in data:
            assert r[0] not in allgenes
            values=[[sum(float(r[k]) for k in slots)/len(slots) for slots in stage] for stage in groups]
            allgenes[r[0]]=values
            if r[0] in GENES:measures[GENES[r[0]]]=values
    assert len(measures)==8
    stages=[];rows=[];bg=[];specificity=[]
    for name,v in measures.items():
        for t,level in zip(STAGES,v):
            unit='coverage' if name in ('recipe','shared') else 'TPM'
            stages.append([name,t,unit,12,round(st.median(level),4),sum(x>0 for x in level),
                           sum(x>=1 for x in level) if unit=='TPM' else ''])
    for i,j in PAIRS:
        ref=delta(measures['recipe'][i],measures['recipe'][j])
        shared=delta(measures['shared'][i],measures['shared'][j])
        ratios=[[x/y for x,y in zip(a,b)] for a,b in zip(measures['recipe'],measures['shared'])]
        relative=delta(ratios[i],ratios[j])
        med={key:log(st.median(vals[i])) for key,vals in allgenes.items() if key not in GENES}
        for name,v in measures.items():
            before,after=v[i],v[j]
            change=delta(before,after)
            rho=st.correlation(change,ref,method='ranked')
            increase=up(before,after)
            rows.append([name,STAGES[i],STAGES[j],increase,up(after,before),
                         round(st.median(change),4),round(rho,4)])
            if name not in PUMPS.values():continue
            leave=[st.correlation(change[:k]+change[k+1:],ref[:k]+ref[k+1:],method='ranked') for k in range(12)]
            specificity.append([name,STAGES[i],STAGES[j],round(rho,4),
                round(st.correlation(change,shared,method='ranked'),4),
                round(st.correlation(change,relative,method='ranked'),4),
                round(min(leave),4),round(max(leave),4)])
            baseline=log(st.median(before))
            closest=sorted(med,key=lambda k:(abs(med[k]-baseline),int(k)))[:200]
            rs=[];incr=[]
            for key in closest:
                values=allgenes[key]
                alt=delta(values[i],values[j])
                incr.append(up(values[i],values[j]))
                if len(set(alt))>1:rs.append(st.correlation(alt,ref,method='ranked'))
            bg.append([name,STAGES[i],STAGES[j],len(incr),sum(x>=increase for x in incr),
                       len(rs),sum(x>=rho for x in rs),round(min(2**med[key]-1 for key in closest),4),
                       round(max(2**med[key]-1 for key in closest),4)])
    write('stages','measure stage unit donors median positive at_least_one_TPM',stages)
    write('change','measure start end up down median_change_log1p2 rank_correlation_with_A',rows)
    write('background','measure start end controls up_at_least_as_often comparable_correlations at_least_as_positive min_baseline_TPM max_baseline_TPM',bg)
    write('specificity','measure start end A_coverage shared_coverage A_over_shared min_leave_one_out max_leave_one_out',specificity)
    print('Gene records',len(allgenes))

if __name__=='__main__':main(*map(Path,sys.argv[1:]))
