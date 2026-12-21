"""Check exact protein and peptide names, plus sequence matches."""
from examine import *
import gzip
def reference():
    records={}
    for x in gzip.open(work/'human.fasta.gz','rt').read().split('>sp|')[1:]:
        head,*seq=x.splitlines()
        records[head.split('|')[0]]=''.join(seq)
    assert records['A0A1B0GTB2']==T and records['P16615'].startswith('MENAHTK')
    return records
ref=reference()
targets={'TUNAR':T,'LINC03112_A':A,'ATP5ME':ref['P56385'],'ATP5MF':ref['P56134'],
         'ATP5MG':ref['O75964'],'SLN':ref['O00631'],'PLN':ref['P26678'],'ATP2A2':ref['P16615']}
# Collect candidate sequences before scanning the bulk reference.
words={norm(s[i:i+n]) for s in targets.values() for i in range(len(s)) for n in range(7,min(80,len(s)-i)+1)}
def scan(tag,it):
    seen=set();total=0
    for seq in it:
        total+=1
        if norm(seq) in words:seen.add(norm(seq))
    for name,t in targets.items():
        hits={w for w in seen if w in norm(t)}
        yield [tag,total,name,len(t),len(hits),max(map(len,hits),default=0)]
def peptides(p):
    with p.open() as f:
        next(f)
        for x in f:yield x.split('\t')[0]
def atlas():
    with (work/'apd.fasta').open() as f:
        for row in f:
            assert row.startswith('>')
            p=next(f).strip()
            assert p
            yield p
out=list(scan('PeptideAtlas_202601',atlas()))
for name in ('PXD050991','PXD069825'):
    out.extend(scan(name,peptides(work/(name+'_peptides.txt'))))
    groups=(work/(name+'_proteinGroups.txt')).read_text().splitlines()[1:]
    assert not any('A0A1B0GTB2' in x or 'TUNAR' in x for x in groups)
    print(name,len(groups),'protein groups without TUNAR')
write('coverage','source records target length distinct_matches longest',out)
for name,s in targets.items():
    if name not in ['TUNAR','LINC03112_A']:continue
    assert not any((name==r[2] and r[4]) for r in out)
    print(name,re.split(r'(?<=[RK])(?!P)',s))
