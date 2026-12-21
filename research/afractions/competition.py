"""Check mass-compatible candidates against tryptic forms in reviewed human proteins."""
import csv
import gzip
import itertools
import json
from pathlib import Path
import re
import sys
from scan import RES,AC,OX,ISO,W,write

def digest(seq):
    pieces=re.split('(?<=[KR])',seq)
    if not pieces[-1]:pieces.pop()
    masses=[sum(RES.get(x,-10000) for x in s) for s in pieces]
    for pos in range(len(pieces)):
        mass=W
        for i in range(pos,min(pos+3,len(pieces))):
            mass+=masses[i]
            if mass>5000:break
            if mass<300:continue
            base=''.join(pieces[pos:i+1])
            for off in range(1+int(pos==0 and base.startswith('M'))):
                s=base[off:]
                if len(s)<7:continue
                m0=mass-off*RES['M']
                methionines=[j for j,r in enumerate(s) if r=='M']
                for ox in range(min(len(methionines),2)+1):
                    for ac in range(1+int(pos==0)):
                        m=m0+ac*AC+ox*OX
                        if m<=4600:yield m,s,ac,ox,methionines

def run(p):
    terms=list(csv.DictReader(open('forms.csv')))
    sets={int(r['form']):set() for r in terms if r['target'].startswith('A_')}
    idx=sorted((float(t['neutral_Da'])-iso*ISO,int(t['form']),iso)for t in terms if int(t['form']) in sets for iso in (0,1))
    bins={}
    for t,i,iso in idx:
        for k in range(int(t*0.99998),int(t*1.00002)+1):bins.setdefault(k,[]).append((t,i,iso))
    for h in gzip.open(p/'ref.gz','rt').read().lstrip('>').split('\n>'):
        acc=h.split('|')[1]
        protein=''.join(h.splitlines()[1:])
        for m,s,ac,ox,met in digest(protein):
            for t,i,iso in bins.get(int(m),()):
                if abs(t-m)>(t+ISO)*12e-6:continue
                for posset in itertools.combinations(met,ox):
                    word=''.join('m' if j in posset else c for j,c in enumerate(s))
                    sets[i].add((round(m,7),word,ac,iso,acc))
    dump={str(i):sorted(entries) for i,entries in sets.items()}
    (p/'competition.json').write_text(json.dumps(dump))
    print('Possible competing forms in the wider search',[(i,len(s)) for i,s in sets.items()])
if __name__=='__main__':run(Path(sys.argv[1]))
