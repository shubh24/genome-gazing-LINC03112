from pathlib import Path
import json,csv,itertools,collections
code=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def aa(s):return ''.join(code.get(s[i:i+3],'?') for i in range(0,len(s)-2,3))
refs=['MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI','MQPLVSPVTKALLVALFVFAILLILYVILWYICRDADCDHGL']
def align(s):
 for half in [s[:len(s)//2],s[len(s)//2:]]:
  for seq in [half,rc(half)]:
   for offset in range(3):
    pep=aa(seq[offset:])
    for ref in refs:
     for j in range(len(pep)-6):
      h=ref.find(pep[j:j+7])
      if h<0:continue
      lo=max(0,j-h);hi=min(len(pep),len(ref)-h+j)
      a=pep[lo:hi];b=ref[lo+h-j:hi+h-j]
      hits=sum(x==y for x,y in zip(a,b))
      yield hits,hits-len(a),lo+h-j,seq[offset+3*lo:offset+3*hi],a
db={r['run_accession']:r for r in csv.DictReader(open('mouse.tsv'),delimiter='\t')}
with open('mouse_candidates.csv','w') as out:
 w=csv.writer(out);w.writerow(['run','pair','matches','errors','first_aa_0','dna','peptide'])
 for path in sorted(Path('.').glob('SRR*.mouse')):
  scores=collections.Counter()
  for l in path.read_text().splitlines():
   n,s=l.split()
   hit=max(align(s),default=None)
   if hit is None:continue
   m,neg,i,nt,a=hit;scores[m]+=1
   if m>=11 and neg>=-2:w.writerow([path.stem,n,m,-neg,i,nt,a])
  print(path.stem,db[path.stem]['sample_title'],sorted(scores.items()))
