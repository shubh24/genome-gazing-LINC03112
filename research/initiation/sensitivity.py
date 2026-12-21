"""Follow-up checks on counts, boundaries and normalization. Uses aggregate files."""
from aggregate import read,save,arms,library,windows
rows=[]
for label,lo,hi in [('main',27,30),('expanded',24,35),('longer',24,38)]:
    for name,zero in [('A',0),('B',-106),('upstream',-339)]:
        for arm in ('solvent','treated'):
            items=[r for r in read('positions') if arms[r['run']]==arm and lo<=int(r['length'])<=hi and abs(int(r['estimated_site'])-zero)<=2]
            copies=sum(int(r['reads']) for r in items)
            left=len({(r['run'],r['left']) for r in items})
            samples=len({r['run'] for r in items})
            known=sum(int(r['known_start']) for r in read('profiles') if r['range']==label and arms[r['run']]==arm)
            rows.append([label,name,arm,samples,copies,len(items),left,known or '',round(1000*copies/known,5) if known else ''])
save('sensitivity','range site arm with_signal reads boundaries_by_run left_by_run known_starts per1000_known_starts',rows)
