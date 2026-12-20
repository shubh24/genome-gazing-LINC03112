"""Check consistency between local and shared tables. Print per-group summaries."""
from pathlib import Path
from statistics import mean
from collections import defaultdict,Counter
import sys,csv
sys.path.insert(0,str(Path(__file__).resolve().parent/'../gse222464'))
import count

def rows(name):
    with open(name,newline='') as f:
        return list(csv.DictReader(f))

def keyed(name):
    data=rows(name+'.csv')
    assert len({r['run'] for r in data})==len(data)==14
    return {r['run']:r for r in data}

metadata=keyed('samples')
manifest=keyed('manifest')
support=keyed('support')
junctions=keyed('junctions')
depth=keyed('depth')
assert sum(int(r['bytes']) for r in manifest.values())==33796906967
assert sum(int(r['pairs']) for r in metadata.values())==340935243
if len(sys.argv)==1:
    counts={r['run']:r for r in rows('../gse222464/counts.csv')}
else:
    counts={run:count.analyze(Path(sys.argv[1]),run) for run in metadata}
values=defaultdict(list)
local=defaultdict(list)
for r in rows('local_joins.csv'):
    local[r['run']].append(r)
for run,m in metadata.items():
    s= support[run]
    c= counts[run]
    k= junctions[run]
    a= depth[run]
    assert all((r['tissue'],r['group'])==(m['tissue'],m['group']) for r in [s,k,a,*local[run]])
    assert int(m['pairs'])==int(c['pairs'])==int(k['pairs'])
    assert int(s['A30'])==int(c['A30'])==sum(int(s[n]) for n in ['FR','RF','ambiguous'])
    assert int(s['covered'])==int(c['covered'])==sum(int(a[str(i)])>0 for i in range(1,130))
    first=[r for r in local[run] if r['donor_last']=='492712' and r['acceptor_first'] in ['493313','493317']]
    assert sum(int(r['pairs']) for r in first)==int(c['first21'])
    assert sum(int(r['A30_same_pair']) for r in first)==int(c['A_first21'])
    values[m['tissue'],m['group']].append((s,c,k))
for label,v in values.items():
    print(*label,'incl/skip',*[sum(int(k[f]) for s,c,k in v) for f in ('either_inclusion','j12_14')],
          'min depth',min(int(s['min']) for s,c,k in v),'original pairs',sum(int(c['pairs']) for s,c,k in v))
    for f in ['A30','A129','A_first21','A129_first21']:
        print(f,sum(int(c[f]) for s,c,k in v),round(mean(int(c[f])*1e8/int(c['pairs']) for s,c,k in v),2))
totals=defaultdict(Counter)
for run,v in local.items():
    for r in v:
        key=(r['donor_last'],r['acceptor_first'],r['crosses_target'])
        for n in ['pairs','distinct','A30_same_pair']:
            totals[key][n]+=int(r[n])
for key,c in sorted(totals.items()):
    print(*key,dict(c))
