"""Draw the observed signal and show why two possible products share the stop."""
import csv
from collections import Counter
from pathlib import Path
from html import escape
import sys

HERE=Path(__file__).resolve().parent
DARK='#16304A'
MUTED='#486176'
TEAL='#007468'
ORANGE='#AC4B12'
BLUE='#275F9C'

def chart():
    with (HERE/'observations.csv').open() as f:
        r={int(x['relative_to_A']):float(x['signal']) for x in csv.DictReader(f)
            if x['stage']=='5dpf' and x['strand']=='fwd' and x['chrom']=='chr1' and 0<=int(x['relative_to_A'])<126}
    assert r=={62:4,66:2,118:6,123:11,124:6}
    with (HERE.parent/'afishraw'/'inserts.csv').open() as f:
        end=[(int(x['first']),int(x['length']),int(x['reads'])) for x in csv.DictReader(f)
             if x['method']=='primary' and x['locus']=='chr1' and x['p_ordinal'] in ('123','124')]
    assert sorted(end)==[(112,27,11),(112,30,6)]
    codons=Counter()
    for pos,val in r.items():
        codons[1+pos//3]+=int(val)
    g=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 646" width="1160" height="646" role="img" aria-labelledby="title desc">',
       '<title id="title">Day 5 ribosome signal in zebrafish on chromosome 1</title>',
       '<desc id="desc">Five sites carry 29 signal units. Two sites at codon 42 carry 17 units. Both predicted starts share a stop.</desc>']
    def box(x,y,w,h,color,rad=0):
        g.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rad}" fill="{color}"/>')
    def text(x,y,words,size=18,ink=DARK,bold=400,anchor='start'):
        g.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{bold}" fill="{ink}">{escape(str(words))}</text>')
    box(0,0,1160,646,'#F3F6F9')
    text(34,43,'Two signals sit just before the stop',32,DARK,700)
    text(34,76,'Zebrafish on day 5   /   Chromosome 1   /   Whole animal   /   One sample from GSE46512',19,MUTED)
    box(26,99,1108,280,'white',12)
    text(50,134,'Signal in each group of three RNA letters',22,DARK,700)
    text(50,161,'Five positions gave 29 signal units. Two estimated positions in the last group gave 11 and 6 units.',18,MUTED)
    box(51,182,439,109,'#FFF3E8',8)
    text(65,208,'All 17 reads start at the same RNA letter',19,ORANGE,700)
    for row,(pos,n,count) in enumerate(sorted(end)):
        y=225+row*29
        box(68,y,n*6,12,ORANGE,3)
        text(266,y+11,f'{count} reads of {n} letters',17,DARK)
    for i in range(1,43):
        x=62+(i-1)*24
        box(x,309,19,7,'#CCD9E1',2)
        if i in [1,5,10,15,20,25,30,35,40,42]:
            text(x+9,338,i,16,MUTED,400,'middle')
        if i in codons:
            n=codons[i]
            col=TEAL if i!=42 else ORANGE
            box(x,309-n*7,19,n*7,col,2)
            text(x+9,302-n*7,n,18,col,700,'middle')
    text(562,366,'Group number in A',16,MUTED,400,'middle')
    box(1082,183,3,133,ORANGE)
    text(1109,296,'Stop',16,ORANGE,700,'middle')
    box(26,395,1108,190,'white',12)
    text(50,431,'Two possible starts lead to the same stop',22,DARK,700)
    text(50,464,'A alone',18,DARK,600)
    text(50,481,'42 amino acids',15,MUTED)
    text(50,528,'Earlier start',18,DARK,600)
    text(50,545,'102 amino acids',15,MUTED)
    box(270,518,480,22,BLUE,3)
    for y in (455,518):
        box(750,y,336,22,TEAL,3)
        box(1086,y-2,6,26,ORANGE)
        text(918,y+17,'A',16,'#FFFFFF',700,'middle')
    text(510,535,'60 extra amino acids',16,'#FFFFFF',700,'middle')
    text(1076,564,'Shared stop',16,ORANGE,700,'end')
    text(34,621,'The signal cannot tell us which start the cell used or whether a complete peptide survived.',19,DARK,600)
    return '\n'.join(g+['</svg>',''])

if __name__=='__main__':
    out=HERE/'end_signal.svg'
    if '--check' in sys.argv:
        assert chart()==out.read_text()
    else:
        out.write_text(chart())
