"""Create an accessible dot plot. Sizes and colors have no statistical meaning."""
import csv
from pathlib import Path
from math import ceil
from statistics import mean
from summarize import groups,rate
D=Path(__file__).resolve().parent
rows=list(csv.DictReader((D/'counts.csv').open()))
assert len(rows)==18
axis=200*ceil(max(rate(r,'A30') for r in rows)/200)
ink,muted,blue,orange='#172c40','#485e70','#166394','#ab421c'
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="596" viewBox="0 0 1000 596" role="img" aria-labelledby="title desc">',
     '<title id="title">Mouse RNA matches in four separate comparisons</title>',
     '<desc id="desc">Each dot is one RNA library. Values on the right give the group means and percent change from the control group.</desc>',
     '<rect width="1000" height="596" rx="12" fill="#fff"/>',
     '<g font-family="Arial, Helvetica, sans-serif" fill="'+ink+'">']
def label(x,y,s,size=16,color=ink,bold=False,align='start'):
    out.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{700 if bold else 400}" text-anchor="{align}">{s}</text>')
def line(x,y,u,v,c='#d5dee6'):
    out.append(f'<path d="M{x} {y} L{u} {v}" stroke="{c}"/>')
def xpos(x):
    return round(341+447*x/axis,2)
label(29,42,'Mouse RNA with a match to the 129-letter region',28,ink,True)
label(30,73,'Each dot shows one sample. A match requires at least 30 consecutive letters in one read.',18,muted)
label(30,116,'Sample source',15,muted,True)
label(341,116,'Matching pairs per 100 million read pairs',15,muted,True)
label(873,116,'Mean',15,muted,True,'end')
label(972,116,'Change',15,muted,True,'end')
line(29,130,971,130)
for value in range(0,axis+1,200 if axis<=1400 else 400):
    x=xpos(value)
    line(x,138,x,502,'#e2e9ee')
    label(x,525,f'{value:,}',14,muted,False,'middle')
names=['Hippocampus','Hippocampus','Cortex','Cultured precursors']
for i,group in enumerate(groups):
    y=176+94*i
    gene=group.split('_')[0].upper()
    label(30,y-3,gene,20,ink,True)
    label(30,y+20,names[i],16,muted)
    if i:line(29,y-46,971,y-46)
    avgs=[]
    for j,(condition,color) in enumerate([('control',blue),('mutant',orange)]):
        data=sorted(rate(r,'A30') for r in rows if r['group']==group and r['condition']==condition)
        avgs.append(mean(data))
        yy=y+(-15 if j==0 else 15)
        label(315,yy+5,condition.capitalize(),16,color,True,'end')
        label(873,yy+6,f'{mean(data):,.1f}',17,color,True,'end')
        for n,val in enumerate(data):
            h=yy+10*(n-(len(data)-1)/2)
            out.append(f'<circle cx="{xpos(val)}" cy="{h}" r="5.4" fill="{color}" stroke="white" stroke-width="1"><title>{val:.1f}</title></circle>')
    label(972,y+6,f'{100*(avgs[1]/avgs[0]-1):+.1f}%',18,ink,True,'end')
line(29,544,971,544)
label(29,575,'GSE222464    /    Mutants lack RNF2 in selected cells or the part of KDM2B that binds DNA.',16,muted)
out.append('</g></svg>')
(D/'rates.svg').write_text('\n'.join(out)+'\n')
