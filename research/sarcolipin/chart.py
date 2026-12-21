"""Plot the preselected window. Use standard Python only."""
import csv
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree

def load(file):
    with open(file+'.csv') as f:
        return list(csv.DictReader(f))
series=load('pair_gate')
retained=mean(int(r['recovered_pairs']) for r in load('retention')[-51:])/28
teal='#00756c'
grey='#657688'
dark='#152e42'
purple='#7643aa'
svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 498" width="900" height="498" role="img" aria-labelledby="title desc">',
     '<title id="title">Sarcolipin contact recovery at four starting angles</title>',
     '<desc id="desc">No displaced start recovered half the contacts. One additional run started at the measured position and averaged 65.2 percent.</desc>',
     '<rect width="900" height="498" fill="#ffffff"/>',
     '<g font-family="Arial,Helvetica,sans-serif">']
def text(x,y,value,size=16,color=dark,bold=0,anchor='start'):
    svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{700 if bold else 400}" text-anchor="{anchor}">{value}</text>')
def rect(x,y,w,h,c):
    svg.append(f'<rect x="{x}" y="{y}" width="{w:.2f}" height="{h}" rx="2" fill="{c}"/>')
def bar(y,v,color):
    rect(183,y,602,13,'#f0f3f6')
    rect(183,y,602*v,13,color)
    text(856,y+13,f'{100*v:.1f}%',16,color,1,'end')
text(32,40,'How many of the 28 known contacts did the model reproduce?',24,dark,1)
text(32,69,'Average during the second half of each one-nanosecond run',17,grey)
for x,c,name in [(32,teal,'Sarcolipin'),(185,grey,'Shuffled sequence')]:
    rect(x,92,17,13,c)
    text(x+24,105,name,16,c,1)
text(484,105,'50% minimum',16,'#884600',1,'middle')
for i,r in enumerate(series):
    y=130+58*i
    text(32,y+24,r['angle']+'° start',18,dark,1)
    bar(y,float(r['sarcolipin']),teal)
    bar(y+20,float(r['shuffle']),grey)
svg.append('<path d="M484 114 V345" stroke="#a95715" stroke-width="2" stroke-dasharray="5 4"/>')
rect(32,363,825,1,'#cbd5df')
text(32,391,'Separate test with sarcolipin already in the measured position',18,dark,1)
text(32,426,'Bound start',16,purple,1)
bar(413,retained,purple)
text(32,468,'The separate test measures how well the model keeps a supplied arrangement.',16,grey)
svg.append('</g></svg>')
out='\n'.join(svg)+'\n'
ElementTree.fromstring(out)
Path('contacts.svg').write_text(out)
