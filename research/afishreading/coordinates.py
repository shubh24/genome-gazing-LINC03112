"""Verify one-to-one coordinates from GRCz11 to Zv9."""
import csv, hashlib, gzip, json
from fetch import A,WORK

def lift():
 """Return all ungapped blocks that cover each 129-base interval."""
 found={c:[] for c in A}
 with gzip.open(WORK/'lift.gz','rt') as f:
  for l in f:
   if not l.strip(): continue
   if l.startswith('chain'):
    _,_,chrom,_,plus,s,_,q,qn,sign,qs,_,id=l.split()
    assert plus=='+'
    a,b=int(s),int(qs)
   elif chrom in A:
    r=list(map(int,l.split()))
    j=A[chrom]-a
    if j>=0 and j+129<=r[0]:
     y=b+j if sign=='+' else int(qn)-(b+j+129)
     found[chrom].append((q,y,sign,id,j,r[0]-j))
    if len(r)>1:
     a+=r[0]+r[1]
     b+=r[0]+r[2]
 return found

def contexts():
 ctx={}
 for c in A:
  s=json.loads((WORK/(c+'.json')).read_text())['dna'].upper()
  expected,=[i for i in csv.DictReader(open('../animalstarts/sequences.csv')) if
             i['assembly']=='danRer11' and i['chr']==c]
  assert int(expected['first'])==A[c]+1
  assert hashlib.sha256(s[:586].encode()).hexdigest()==expected['context_sha256']
  assert s[457:460]=='ATG' and s[583:586]=='TGA'
  ctx[c]=s
 return ctx

if __name__=='__main__':
 print(lift())
 for c,v in contexts().items(): print(c,len(v))
