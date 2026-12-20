"""Generate balanced keys or test the scanner. Work in this directory."""
import sys,csv,tempfile,subprocess
from pathlib import Path
sys.path.insert(0,'../../rna-pairs')
from fields import sub,rc
ids={r['id'] for r in csv.DictReader(open('../natural/phenotypes.csv'))}
keys=[]
controls=[]
for v in csv.DictReader(open('../natural/variants.csv')):
    if v['id'] not in ids or v['filter']!='PASS':continue
    x=int(v['position'])
    for key in ('ref','alt'):
        block=sub(x-25,x-1)+v[key]+sub(x+1,x+25)
        expected=1<<len(keys)
        keys.append(f'{expected} {rc(block[15:36])}\n')
        controls.append((expected,rc(block)))
        controls.append((0,block))
assert len(keys)==10 and len(set(k.split()[1] for k in keys))==10
if '--test' in sys.argv:
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)
        (p/'keys').write_text(''.join(keys))
        subprocess.run(['cc','-O3','../../rna-pairs/scan.c','-o',p/'scan'],check=True)
        inp=''.join(s+'\n' for n,s in controls)
        result=subprocess.run([p/'scan',p/'keys'],input=inp,capture_output=True,text=True,check=True)
        calls=[(int(i),int(n)) for i,n,s in map(str.split,result.stdout.splitlines())]
        assert set(dict(calls))=={i for i,(n,s) in enumerate(controls,1) if n}
        for i,mask in calls:
            n=controls[i-1][0]
            opposite=n*2 if i%4==1 else n//2
            assert mask & n and not (mask & opposite)
        print('Five paired allele controls passed. Ten reverse controls passed.')
else:
    sys.stdout.writelines(keys)
