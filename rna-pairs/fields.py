import json
from pathlib import Path
root=Path(__file__).resolve().parent
locus=json.loads((root/'locus.json').read_text())
def sub(a,b):return locus['dna'][a-1-locus['start']:b-locus['start']].upper()
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
target=sub(2584026,2584154)
assert target==json.loads((root.parent/'human.json').read_text())['dna'].upper()
ends=[2583843,2568336,2570010,2583839,2604999,2609105]
assert sub(2567293,2567294)=='CT'
joins=[sub(2567242,2567292)+sub(e+1,e+51) for e in ends]
def windows(seq,k):return {seq[i:i+k] for i in range(len(seq)-k+1)}
def words():
 for s in (target,rc(target)):
  for w in sorted(windows(s,21)):yield 1,w
 for i,s in enumerate(joins):
  for x in (s,rc(s)):
   for j in [40,41]:yield 2<<i,x[j:j+21]
def flags(s):
 tags=[]
 for j in [21,30]:
  if any(w in target or w in rc(target) for w in windows(s,j)):tags.append('recipe'+str(j))
 for i,x in enumerate(joins):
  if x[39:63] in s or rc(x[39:63]) in s:tags.append(str(ends[i]))
 return tags
if __name__=='__main__':
 import subprocess
 (root/'keys.txt').write_text(''.join(f'{n} {w}\n' for n,w in words()))
 tests=[(1,t[i:i+51]) for t in [target,rc(target)] for i in range(79)]+[(2<<i,t[j:j+51]) for i,s in enumerate(joins) for t in [s,rc(s)] for j in range(12,40)]
 result=subprocess.run(['./scan','keys.txt'],input=''.join(s+'\n' for n,s in tests)+'N'*51+'\n',capture_output=True,text=True,check=True)
 assert len(result.stdout.splitlines())==len(tests)
 for (n,s),line in zip(tests,result.stdout.splitlines()):
  _,m,t=line.split();assert int(m)&n and t==s and flags(s)
 print('Passed',len(tests),'test matches and 1 negative')
