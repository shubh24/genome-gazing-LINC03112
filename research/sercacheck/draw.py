"""Plot whole-gene transcript levels in three stages. No individual sample IDs."""
import csv
from pathlib import Path
D=Path(__file__).resolve().parent
data=list(csv.DictReader((D/'donors.csv').open()))
ink='#193341'
muted='#435d6a'
svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 950 460" width="950" height="460" role="img" aria-labelledby="title desc">',
     '<title id="title">RNA in neural cultures from twelve donors</title>',
     '<desc id="desc">LINC03112 RNA increased from stem cells to neurons in all twelve donors. TUNAR decreased in all twelve. ATP2A2 decreased in ten.</desc>',
     '<rect width="950" height="460" fill="white"/>','<g font-family="Arial, Helvetica, sans-serif">']
def label(x,y,text,size=16,color=ink,anchor='start',bold=False):
 svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}" font-weight="{700 if bold else 400}">{text}</text>')
def line(a,b,c,d,color='#d5dfe6',width=1):
 svg.append(f'<path d="M{a} {b} L{c} {d}" fill="none" stroke="{color}" stroke-width="{width}"/>')
label(24,37,'RNA levels during neural development',26,bold=True)
label(24,67,'Median of 12 donors at each stage. Each chart has its own scale.',17,muted)
for j,(gene,limit,color) in enumerate([('LINC03112',10,'#006966'),('TUNAR',50,'#8f441d'),('ATP2A2',200,'#3c528d')]):
 left=j*310+46
 center=left+117
 rows=[r for r in data if r['gene']==gene]
 assert [r['end'] for r in rows]==['NPC','Neuron','Neuron']
 values=list(map(float,[rows[0]['median_before'],rows[0]['median_after'],rows[1]['median_after']]))
 label(center,112,gene,21,color,'middle',True)
 points=[]
 for i in range(3):
  y=318-i*89
  line(left-7,y,left+245,y)
  label(left-13,y+5,str(int(limit*i/2)),13,muted,'end')
 for i,(val,stage) in enumerate(zip(values,['Stem cells','Precursors','Neurons'])):
  x=left+26+i*96
  y=round(318-val/limit*178,2)
  if i:line(*points[-1],x,y,color,3)
  points.append((x,y))
  label(x,345,stage,14,muted,'middle')
 for (x,y),val in zip(points,values):
  svg.append(f'<circle cx="{x}" cy="{y}" r="6" fill="{color}" stroke="white" stroke-width="1.5"/>')
  label(x,y-14,f'{val:.2f}',16,color,'middle',True)
 direction='rose' if j==0 else 'fell'
 number=rows[2]['up' if j==0 else 'down']
 label(center,384,f'RNA {direction} in {number} of 12 donors',16,color,'middle',True)
line(25,407,925,407)
label(25,436,'GSE67528   /   Whole-gene RNA in transcripts per million. Changes compare stem cells with neurons.',15,muted)
svg+=['</g></svg>']
(D/'context.svg').write_text('\n'.join(svg)+'\n')
