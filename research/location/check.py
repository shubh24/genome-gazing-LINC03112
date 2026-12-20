import csv, json, itertools
from pathlib import Path
from collections import Counter

here = Path(__file__).resolve().parent
root = here.parents[1]
def rc(seq):
    return seq.upper().translate(str.maketrans('ACGT','TGCA'))[::-1]

code = dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),
                'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
ref = rc(json.loads((root / 'human.json').read_text())['dna'])
blocks = []
for block in (root/'blocks.maf').read_text().split('a score=')[1:6]:
    rows = [line.split() for line in block.splitlines() if line.startswith('s ')]
    blocks.append({r[1].split('.')[0]:r[-1] for r in rows})
with (root / 'comparisons.csv').open() as source:
    ids = [row['assembly_or_species'] for row in csv.DictReader(source)
           if row['source']=='UCSC' and row['status']=='intact']
assert len(ids)==39 and 'hg38' in ids
def seq(name):
    return rc(''.join(b[name] for b in blocks).replace('-','')[:129])
assert seq('hg38') == ref
from random import Random
# Kyte and Doolittle scale multiplied by ten. Integers avoid rounding ties.
kd=dict(zip('ARNDCQEGHILKMFPSTWYV',[18,-45,-35,-35,25,-35,-35,-4,-32,45,38,-39,19,28,-16,-8,-7,-9,-13,42]))
def translate(s):
    p=''.join(code[s[i:i+3]] for i in range(0,len(s),3))
    assert len(p)==43 and p[-1]=='*' and p.startswith('M') and '*' not in p[:-1]
    return p[:-1]
peptides={name:translate(seq(name)) for name in ids}
with open(root/'research/evolution/frames.csv') as f:
    b=next(r['predicted_if_ATG_and_stop'] for r in csv.DictReader(f) if r['assembly']=='hg38')
assert len(b)==73
def scan(p,n):
    sums=[0]
    for a in p:sums.append(sums[-1]+kd[a])
    return max((sums[i+n]-sums[i],-i) for i in range(len(p)-n+1))
def charges(t):
    return [sum(a in types for a in t) for types in ['KR','DE']]
with open(here/'windows.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('assembly frame length first last mean N_KR N_DE C_KR C_DE'.split())
    for name,p in sorted(peptides.items())+[('hg38_B',b)]:
        for n in [17,19,21]:
            score,neg=scan(p,n)
            i=-neg
            w.writerow([name,'B' if name=='hg38_B' else 'A',n,i+1,i+n,round(score/(10*n),4),
                        *charges(p[:i]),*charges(p[i+n:])])
rng=Random(772)
with open(here/'order.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('frame assemblies_example identical_assemblies peak19 trials equal_or_higher'.split())
    for p,count in sorted(Counter(peptides.values()).items())+[(b,1)]:
        threshold=scan(p,19)[0]
        trials=10000
        k=0
        x=list(p[1:])
        for _ in range(trials):
            rng.shuffle(x)
            k+=scan('M'+''.join(x),19)[0]>=threshold
        name=next((a for a in sorted(peptides) if peptides[a]==p),'hg38_B')
        w.writerow(['B' if p==b else 'A',name,count,round(threshold/190,4),trials,k])
