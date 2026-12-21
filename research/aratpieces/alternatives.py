"""Match lower-mass alternate fragments with rat sequences after checking the test scores."""
from collections import Counter
import re
import sys
from pathlib import Path

from survey import ROOT,AA,W,canon,forms,getproteins,read,write

def inspect(w):
    prot=getproteins(w)
    genes={}
    for block in (w/'rat.fasta').read_text().lstrip('>').split('\n>'):
        desc=block.splitlines()[0]
        g=re.search(r'\bGN=(\S+)',desc)
        genes[desc.split('|')[1]]=g[1] if g else '-'
    row=[r for r in read(ROOT/'scores.csv') if r['top']=='50']
    a={r['index']:r for r in row if r['model']=='A'}
    others=[r for r in row if r['model']=='other']
    out=[]
    for seq,count in Counter(r['seq'] for r in others).most_common():
        b=[r for r in others if r['seq']==seq]
        ids=sorted(id for id,s in prot.items() if canon(seq) in canon(s))
        exact=sorted({genes[k] for k in ids if seq in prot[k]})
        equal=sorted({genes[k] for k in ids})
        out.append([seq,count,sum(int(x['passes']) for x in b),sum(float(x['score'])>float(a[x['index']]['score']) for x in b),
                    ' '.join(ids),' '.join(exact),' '.join(equal)])
    write('alternatives','sequence tested passed outscored_A accessions_IL exact_gene gene_IL',out)
    act='EITALAPSTMK'
    assert act in prot['P60711']
    mass=W+sum(AA[x] for x in act)
    write('actin','actin mass_Da rat_start ox acetyl target_Da difference_Da',[
          [act,round(mass,7),seq.upper(),ox,ac,round(m,7),round(mass-m,7)] for part,seq,ox,ac,m in forms() if part=='start'])

if __name__=='__main__':inspect(Path(sys.argv[1]))
