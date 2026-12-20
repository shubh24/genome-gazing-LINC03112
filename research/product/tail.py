"""Check the sequence after A codon 35. Standard Python. No network access."""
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
dna={k:seq(k) for k in ids if k!='hg38'}
assert all(len(s)==129 and code[s[-3:]]=='*' for s in dna.values())
with (here/'sites.csv').open('w', newline='') as out:
    w=csv.writer(out)
    w.writerow(['position','human_codon','human_aa','assemblies_with_different_codon',
                'assemblies_with_different_aa','nonhuman_codon_counts','nonhuman_aa_counts'])
    for i in range(0,126,3):
        c=ref[i:i+3]
        codons=Counter(s[i:i+3] for s in dna.values())
        residues=Counter(code[s[i:i+3]] for s in dna.values())
        fmt=lambda values:' '.join(f'{k}={v}' for k,v in sorted(values.items()))
        w.writerow([1+i//3,c,code[c],38-codons[c],38-residues[code[c]],fmt(codons),fmt(residues)])
def aa(s):
    return ''.join(code[s[j:j+3]] for j in range(0,len(s),3))
with (here/'tails.csv').open('w', newline='') as out:
    w=csv.writer(out)
    w.writerow(['assembly','codons36_42','residues36_42','codons40_42','residues40_42'])
    for name,s in sorted(dna.items()):
        w.writerow([name,s[105:126],aa(s[105:126]),s[117:126],aa(s[117:126])])
for first in [36,37,38,40]:
    i=(first-1)*3
    tails=[s[i:126] for s in dna.values()]
    print(first,'to 42',Counter(map(aa,tails)), 'DNA strings',len(set(tails)),
          'different from human',sum(t!=ref[i:126] for t in tails))
windows=[]
for i in range(36):
    target=aa(ref)[i:i+7]
    windows.append(sum(aa(s)[i:i+7]==target for s in dna.values()))
print('7-residue matching counts', Counter(windows))
# Kyte and Doolittle 1982, https://web.expasy.org/protscale/pscale/Hphob.Doolittle.html
kd=dict(zip('ARNDCQEGHILKMFPSTWYV',[1.8,-4.5,-3.5,-3.5,2.5,-3.5,-3.5,-.4,-3.2,4.5,3.8,-3.9,1.9,2.8,-1.6,-.8,-.7,-.9,-1.3,4.2]))
human=aa(ref)[:-1]
for n in (17,19,21):
    score,i=max((sum(kd[x] for x in human[j:j+n])/n,j) for j in range(43-n))
    print('peak window',i+1,i+n,'mean',round(score,3),'residues after window',42-i-n)
