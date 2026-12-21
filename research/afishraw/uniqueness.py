"""Recheck both endpoint prefixes against the full Zv9 assembly, as in E116."""
from reference import WORK, save, sequences
from score import loadrefs
from pathlib import Path
import subprocess

refs=loadrefs('pairrefs')
words=[]
for idx,(_,chrom,offset,p,seq) in refs.items():
    for pos,region in [(-14,'end'),(-140,'prior')]:
        dna=seq[pos-offset:pos-offset+27]
        assert len(dna)==27 and 'N' not in dna
        words.append((idx,chrom,p,region,dna))
src=Path('../afishreading/unique.c').read_text()
assert '#define MAX 1000' in src
(WORK/'unique.c').write_text(src.replace('#define MAX 1000',f'#define MAX {len(words)}'))
subprocess.run(['cc','-O3','-std=c99',str(WORK/'unique.c'),'-o',str(WORK/'unique')],check=True)
(WORK/'words').write_text(''.join(w+'\n' for *_,w in words))
with (WORK/'counts').open('w') as dest:
    proc=subprocess.Popen([str(WORK/'unique'),str(WORK/'words')],stdin=subprocess.PIPE,stdout=dest)
    for c,s in sequences():
        proc.stdin.write(s)
        proc.stdin.write(b'\n')
    proc.stdin.close()
    assert proc.wait()==0
out=(WORK/'counts').read_text().splitlines()
assert int(out[0])==1409002136
rows=[]
for (idx,c,p,region,_),line in zip(words,out[1:],strict=True):
    ex,near=map(int,line.split())
    assert ex>=1
    rows.append([idx,c,p,region,ex,near])
save('paired_mapping','index chrom stop_first_one_based side exact one_change',rows)
print(len(rows),sum(a==1 and b==0 for *_,a,b in rows))
