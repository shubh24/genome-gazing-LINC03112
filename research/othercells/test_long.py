from align import *
import subprocess
s=g[2970:3172]+g[3776:3895]+g[4078:4350]
neg=g[2970:4350]
seqs=[s,rc(s),neg,rc(neg),alt,rc(alt),'N'*150]
res=subprocess.run(['./long'],input='\n'.join(seqs)+'\n',capture_output=True,text=True,check=True)
assert res.stderr.split()==[str(len(seqs)),str(sum(map(len,seqs)))]
assert set(int(l.split()[0]) for l in res.stdout.splitlines())==set(range(1,7))
for i,s in enumerate(seqs):
 keys={k for d,k,score,l,h,a,b,m,n,q in screen(s) if q>=.85 and h-l>= (60 if k.startswith('join') else 100)}
 if i<2:assert {'A','late','join1b','join2'}<=keys
 if 2<=i<4:assert keys=={'A','late'},keys
 if 4<=i<6:assert keys=={'alt'},keys
 if i==6:assert not keys
print('Controls passed.')
