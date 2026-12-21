"""Check the search on known fragments around each start in both orientations."""
from helpers import *
import subprocess
good,_=indexes()
gene,z,seq=next(refs())
inputs=[]
truth={}
for label,offset in [('A',0),('B',-106),('upstream',-339)]:
    for n in range(24,36):
        for gap in range(10,16):
            start=z+offset-gap
            part=seq[start:start+n]
            assert len(part)==n
            for sense,insert in [('+',part),('-',rc(part))]:
                inputs.append(('CCC'+insert+'A'*50)[:50])
                truth[len(inputs)]=(label,n,sense,gap,offset)
inputs.extend(['N'*50,'AC'*25,'G'*50,'A'*50])
proc=subprocess.run([str(root/'screen'),str(root/'refs.tsv')],input='\n'.join(inputs)+'\n',text=True,capture_output=True,check=True)
rows=defaultdict(Counter)
for row in proc.stdout.splitlines():
    typ,i,s=row.split()
    assert typ=='T' and int(i) in truth
    label,n,sense,gap,base=truth[int(i)]
    group='main' if 27<=n<=30 else 'extra'
    c=rows[label,group,sense];c['detected']+=1
    result,x=parse(s,good)
    if x:
        assert x[0]=='LINC03112' and x[1]==base-gap and sense=='+'
        c['matched']+=1
        c['length']+=int(n==x[2])
        c['used']+=int(x[2] in (range(27,31) if group=='main' else range(24,36)))
assert sum(r['detected'] for r in rows.values())==len(truth)
save('recovery','site range strand tested exact_anchor exact_length kept_in_range',[[*k,c['detected'],c['matched'],c['length'],c['used']] for k,c in rows.items()])
print(len(truth),'matches, four negative controls')
