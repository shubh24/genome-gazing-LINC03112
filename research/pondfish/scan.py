"""Check the three intervals reported by Pond. Run in this directory."""
import csv
import hashlib
import itertools
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'rna-pairs'))
from fields import rc, sub

RECORDS = [
    ('Raja brachyura','NC_137366.1',8694934,8695060,'+'),
    ('Callorhinchus milii','NW_024704745.1',79666181,79666307,'-'),
    ('Somniosus microcephalus','NC_140996.1',217738694,217738820,'-'),
]
CODE = dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),
    'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
HUMAN = rc(sub(2584026,2584154))

def translate(s):
    return ''.join(CODE[s[i:i+3]] for i in range(0,129,3))

def fetch(work):
    for _,tag,a,b,_ in RECORDS:
        path = work / (tag+'.fa')
        if not path.exists():
            url = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore'
                   f'&id={tag}&seq_start={a-200}&seq_stop={b+200}&rettype=fasta&retmode=text')
            subprocess.run(['curl','-fsSL','--retry','2','--max-time','15',url,'-o',path],check=True)
            time.sleep(.44)

def compare(s):
    p=translate(s)
    h=translate(HUMAN)
    changes=[x+str(i)+y for i,(x,y) in enumerate(zip(h[:42],p[:42]),1) if x!=y]
    differences=[i for i,(x,y) in enumerate(zip(HUMAN,s)) if x!=y]
    return [s[:3],s[-3:],len(differences),sum(i%3==2 for i in differences),
            round(100*sum(x in 'GC' for x in s[2:126:3])/42,1),
            42-len(changes),' '.join(changes) or 'none',p[32]+p[37]+p[39],p[:-1]]

def scan(work):
    for species,tag,a,b,direction in RECORDS:
        head,*lines=(work/(tag+'.fa')).read_text().splitlines()
        raw=''.join(lines).upper()
        assert head.startswith(f'>{tag}:{a-200}-{b+200} ') and len(raw)==527
        matches=[]
        for strand,x in [('+',raw),('-',rc(raw))]:
            for i in range(len(x)-128):
                s=x[i:i+129]
                if s[:3]!='ATG' or s[-3:] not in {'TGA','TAG','TAA'} or set(s)-set('ACGT'):continue
                if '*' in translate(s)[:-1]:continue
                pos=a-200+(i if strand=='+' else len(x)-i-129)
                matches.append((strand,pos,x,i,s))
        assert len(matches)==1,[(q[0],q[1]) for q in matches]
        strand,pos,x,i,s=matches[0]
        assert strand==direction and i>=106
        yield [species,tag,a,b,pos,pos+128,strand,*compare(s),x[i-106:i-103],
               x[i-10:i+7],x[i-3],x[i+3],s,hashlib.sha256(raw.encode()).hexdigest()]

if __name__=='__main__':
    work=Path(sys.argv[1])
    fetch(work)
    rows=list(scan(work))
    with open('fish.csv','w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow('species accession printed_start printed_end start1 end1 strand start stop DNA_changes third_changes GC3_percent AA_matches AA_changes sites33_38_40 prediction B_minus106 A17 minus3 plus4 DNA window_sha256'.split())
        writer.writerows(rows)
