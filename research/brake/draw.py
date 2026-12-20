import csv
from pathlib import Path
def read(f):
 return {r['run']:r for r in csv.DictReader(open(f+'.csv'))}
t,r=read('tpm'),read('runs')
runs=['SRR'+str(6144792+i) for i in range(7)]
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="790" height="480" viewBox="0 0 790 480" font-family="Arial,sans-serif" fill="#142C41"><title>RNA during withdrawal of RNF2 support in human stem cells</title><rect width="790" height="480" fill="#f7fafc"/>']
def text(x,y,s,size=14,anchor='start',color='#142C41',bold=400):
 svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{bold}" text-anchor="{anchor}">{s}</text>')
text(32,35,'RNA after withdrawal of RNF2 support',23,bold=700)
text(32,59,'Human embryonic stem cells   /   GSE104690   /   One RNA sample per day')
for panel,(label,values,maximum,col) in enumerate([
 ('RNF2 RNA in transcripts per million',[float(t[x]['RNF2']) for x in runs],20,'#6752a7'),
 ('RNA over the 129 letters in normalized coverage units',[float(r[x]['recipe']) for x in runs],5,'#00786c')]):
 top=104+panel*179
 text(32,top-12,label,16,color=col,bold=700)
 for i in range(3):
  y=top+i*56
  svg.append(f'<path d="M82 {y}H742" stroke="#c9d6dd"/>')
  text(64,y+5,f'{maximum*(2-i)/2:g}',13,'end')
 for i,v in enumerate(values):
  x=116+98*i;h=112*v/maximum
  svg.append(f'<rect x="{x-25}" y="{top+112-h}" width="50" height="{h}" fill="{col}"/>')
  text(x,top+105-h,f'{v:.2f}',14,'middle',col,700)
  if panel:text(x,top+134,'Day '+str(i),13,'middle')
text(32,458,'Day 0 had very few reads. The two panels use different units. The study did not measure peptide levels.',14)
Path('timecourse.svg').write_text('\n'.join(svg+['</svg>']))
