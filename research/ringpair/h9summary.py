"""Summarize both the pooled comparison and comparisons by suffix. Run without arguments for saved tables only."""
import csv,sys,hashlib
from pathlib import Path
from statistics import mean
from collections import Counter
def read(p):
    return list(csv.DictReader(open(p+'.csv')))
def write(p,rows):
    with open(p+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
data=read('h9_counts')
info={r['run']:r for r in read('h9_author')}
sources={r['run']:r for r in read('h9_manifest')}
assert len(data)==6 and set(info)==set(sources)=={r['run'] for r in data}
assert sum(int(x['bytes']) for x in sources.values())==20818795563
for r in data:
    assert r['title']==info[r['run']]['title']
    r['suffix']=info[r['run']]['suffix']
    r['state']='control' if 'wildtype' in r['title'] else 'loss'
    assert int(r['A30'])>=int(r['A40'])>=int(r['A60'])>=int(r['A90'])>=int(r['A129'])
features='A30 A40 A60 A90 A129 distinct_A30 first shared shared129 alternate intronic upstream PAX6 SOX1 RNF2 RING1 join12_2583843 join21_2583843 join12_2609105 join21_2609105'.split()
rates=[]
for r in data:
    rates.append(dict(run=r['run'],state=r['state'],suffix=r['suffix'],**{k:round(int(r[k])*1e8/int(r['pairs']),5) for k in features}))
write('h9_rates',rates)
summaries=[]
for feat in features:
    for group in ('all','a','b'):
        vals=[[int(r[feat])*1e8/int(r['pairs']) for r in data if r['state']==state and group in ('all',r['suffix'])] for state in ('control','loss')]
        a,b=map(mean,vals)
        summaries.append(dict(feature=feat,group=group,n_control=len(vals[0]),n_loss=len(vals[1]),control=round(a,5),loss=round(b,5),ratio=round(b/a,5) if a else ''))
    a,b=[mean(r[key] for r in summaries[-2:]) for key in ('control','loss')]
    summaries.append(dict(feature=feat,group='equal_suffix_weight',n_control=3,n_loss=3,control=round(a,5),loss=round(b,5),ratio=round(b/a,5) if a else ''))
write('h9_summary',summaries)
for r in summaries:
    if r['feature'] in ('A30','shared','PAX6','SOX1','RNF2','RING1','join12_2583843'):print(*r.values())
if len(sys.argv)>1:
    from h9scan import metadata,rc,target,ref,joins,folder
    import re
    patterns={}
    for k in (30,40,60,90,129):
        patterns['A'+str(k)]=re.compile('|'.join(target[j:j+k] for j in range(130-k)))
    patterns['join12_2583843']=re.compile(joins[0][39:63])
    patterns['join12_2609105']=re.compile(joins[-1][39:63])
    # Independently identify the coding sequence at positions 280 to 295. Require unique flanks in RING1.
    left,right=ref[258:279],ref[295:316]
    assert ref.count(left)==ref.count(right)==1
    window=ref[279:295]
    assert window[7:10]=='CCC'
    variant=window[:9]+window[10:]
    # Every 30-base target match contains a full 15-base block starting on the target grid.
    grid=[target[i:i+15] for i in range(0,115,15)]
    assert all(any(t in target[j:j+30] for t in grid) for j in range(100))
    rows=[]
    for row in data:
        p=folder/(row['run']+'.pairs')
        assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256']
        totals=Counter()
        for line in p.open():
            seq=line.split()[2]
            mates=[seq[:150],seq[150:],rc(seq[:150]),rc(seq[150:])]
            joined='|'.join(mates)
            if any(t in joined for t in grid):
                totals.update(k for k,w in patterns.items() if k.startswith('A') and w.search(joined))
            totals.update(k for k,w in patterns.items() if k.startswith('join') and w.search(joined))
            states=set()
            for t in mates:
                x,y=t.find(left),t.find(right)
                if x<0 or y<x+21:continue
                s=t[x+21:y]
                states.add('reference' if s==window else 'one_less_C' if s==variant else 'other')
            if states:totals.update(states if len(states)==1 else ['conflict'])
        for k in patterns:assert totals[k]==int(row[k]),(row['run'],k,totals[k],row[k])
        rows.append(dict(run=row['run'],state=row['state'],**{k:totals[k] for k in ['reference','one_less_C','other','conflict']}))
        print('Checked',rows[-1],flush=True)
    write('h9_local',rows)
