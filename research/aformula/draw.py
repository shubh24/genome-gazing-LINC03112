"""Write cuts.svg from E110 predictions and the published E102 score table."""
from html import escape
from pathlib import Path
import csv
import sys
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent

def records(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f))

def render():
    p = {r['variant']:r for r in records('precursors.csv')}
    ions = {(r['variant'],r['ion']):float(r['mz']) for r in records('fragments.csv')
            if r['charge']=='1' and r['loss']=='none'}
    a,act = p['A_AcOx'],p['actin']
    assert a['formula']==act['formula'] and a['neutral_Da']==act['neutral_Da']
    obs, = [r for r in records('../afractions/proxi_scores.csv') if r['index']=='5' and r['top']=='50']
    assert obs['alt_peptide']==act['sequence'] and obs['ions']=='y1+1' and obs['alt_breaks']=='9'
    ink,sub = '#102A43','#40586A'
    elements = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 726" width="1100" height="726" role="img" aria-labelledby="title desc">',
                '<title id="title">Two peptides with equal mass give different smaller pieces</title>',
                '<desc id="desc">Both chains end in K. Their final three letters are VTK and TMK. The shared K was the only A match in one spectrum from human brain tissue. Actin matched nine cuts.</desc>']
    def box(x,y,w,h,fill,rounding=0):
        elements.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rounding}" fill="{fill}"/>')
    def text(x,y,content,size,weight=400,color=ink,anchor='start',mono=False):
        font='Courier New,monospace' if mono else 'Arial,Helvetica,sans-serif'
        elements.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="{font}" font-size="{size}" font-weight="{weight}" fill="{color}">{escape(str(content))}</text>')
    box(0,0,1100,726,'#F1F5F7')
    text(40,54,'Same atoms, different chains',37,700)
    text(40,94,f"Both pieces have the formula {a['formula']} and a mass of {float(a['neutral_Da']):.4f} Da.",24,400,sub)
    for top,n,title in [(122,1,'Cut before the last letter. Both pieces end in K.'),
                        (359,3,'Cut three letters from the end. The pieces differ.')]:
        box(26,top,1048,219,'#FFFFFF',16)
        text(49,top+43,title,27,700)
        text(50,top+78,'PREDICTION',17,700,sub)
        text(282,top+78,'Dashes show the cut',19,400,sub)
        text(1039,top+78,'Signal (m/z, charge 1)',19,400,sub,'end')
        for j,(r,label) in enumerate([(a,'Modified A'),(act,'Actin')]):
            y=top+117+j*59
            seq=r['sequence']
            col,base=('#125654','#D2F1E9') if n==1 or j==0 else ('#853B08','#FDE5CC')
            text(49,y+10,label,25,700)
            for k,letter in enumerate(seq):
                x=765-(len(seq)-1-k)*48
                mark=k>=len(seq)-n
                box(x-19,y-22,38,45,base if mark else '#EDF2F6',6)
                text(x,y+10,letter,29,700,col if mark else sub,'middle',True)
            x=765-n*48+24
            elements.append(f'<path d="M {x} {y-27} v54" stroke="#183D56" stroke-width="3.5" stroke-dasharray="6 4"/>')
            text(1039,y+10,f"{ions[r['variant'],'y'+str(n)]:.4f}",31,700,col,'end',True)
    box(26,597,1048,108,'#123249',16)
    text(49,631,'OBSERVED IN ONE SPECTRUM FROM HUMAN BRAIN TISSUE   ·   E102, INDEX 5',18,700,'#AADDE4')
    text(49,678,f"Actin matched {obs['alt_breaks']} of {len(act['sequence'])-1} cuts. Only the shared K matched A.",27,700,'#FFFFFF')
    elements.append('</svg>')
    output='\n'.join(elements)+'\n'
    ET.fromstring(output)
    return output

if __name__=='__main__':
    path=ROOT/'cuts.svg'
    if '--check' in sys.argv:
        assert path.read_text()==render()
    else:
        path.write_text(render())
