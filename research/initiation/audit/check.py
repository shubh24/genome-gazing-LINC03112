"""Recalculate the saved audit totals without sequence files."""
import csv
from collections import Counter
from pathlib import Path

base=Path(__file__).resolve().parent
def read(f):
    with (base/(f+'.csv')).open() as source:
        return list(csv.DictReader(source))
runs=['SRR191650'+str(i) for i in range(65,71)]
starts={'A':0,'B':-106,'earlier':-339}
obs=read('beginnings')
assert len(set((r['run'],r['length'],r['left']) for r in obs))==len(obs)
offsets=read('offsets')
frames=read('frames')
peaks=read('peaks')
assert len(offsets)==len(frames)==36
assert len(peaks)==324
initial={(x['run'],int(x['left'])):int(x['reads']) for x in read('../anchor_positions')}
assert initial=={(x['run'],int(x['left'])):int(x['reads']) for x in obs if x['length']=='21'}
for o,f in zip(offsets,frames):
    k=o['run'],o['length'],o['count']
    assert k[0] in runs and k[1] in ('21','24','27') and k[2] in ('positions','reads')
    assert k==(f['run'],f['length'],f['count'])
    assert int(o['held_all'])>=int(o['held_near'])>=int(o['held_peak'])
    assert int(o['phase_pass'])==int(f['phase_pass'])==int(int(o['held_interior'])>=100 and 2*int(o['held_phase'])>=int(o['held_interior']))
    positions=Counter({int(r['left']):1 if k[2]=='positions' else int(r['reads']) for r in obs if (r['run'],r['length'])==k[:2]})
    for name,phase in [('A',0),('B',2),('other',1)]:
        n=sum(c for p,c in positions.items() if 9<=p+int(o['phase_offset'])<=103 and (p+int(o['phase_offset']))%3==phase)
        assert n==int(f[name])
    assert sum(int(f[x]) for x in ['A','B','other'])==int(f['total'])
    rset=[r for r in peaks if (r['run'],r['length'],r['count'])==k]
    assert len(rset)==len(set((r['method'],r['start']) for r in rset))==9
    for r in rset:
        dx={'control':int(o['offset']),'fixed12':12,'fixed13':13}[r['method']]
        assert dx==int(r['offset'])
        center=starts[r['start']]-dx
        assert positions[center]==int(r['exact'])
        assert sum(c for p,c in positions.items() if abs(p-center)<=2)==int(r['near'])
        assert sum(c for p,c in positions.items() if 3<=abs(p-center)<=12)==int(r['flank'])
for unit,site,tally in [('positions','B',[0,2,1,2,2,2]),('reads','B',[0,2,4,3,7,11]),('reads','A',[1,0,0,1,2,0])]:
    assert [int(x['near']) for x in peaks if (x['length'],x['method'],x['count'],x['start'])==('24','control',unit,site)]==tally
print('The six 5-prime start checks passed.')
