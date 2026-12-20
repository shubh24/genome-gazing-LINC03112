import csv,math,statistics as st
from pathlib import Path
rows=[r for r in csv.DictReader(open('changes.csv')) if r['stage1']=='iPSC' and r['group']!='median']
rows.sort(key=lambda r:float(r['relative_fold']))
assert len(rows)==12
navy='#142C41';teal='#007B70';blue='#4265B3';grey='#526777'
out=['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="740" viewBox="0 0 960 740" role="img" aria-labelledby="title desc"><title id="title">Human RNA in 12 donors</title><desc id="desc">Both the recipe and the shared section have higher coverage in neurons for all twelve donors. The relative increase varies.</desc><rect width="960" height="740" fill="white"/>']
def txt(x,y,s,c=navy,size=16,b=400,anchor='start'):
 out.append(f'<text x="{x}" y="{y}" fill="{c}" font-family="Arial,sans-serif" font-weight="{b}" font-size="{size}" text-anchor="{anchor}">{s}</text>')
def line(x,y,X,Y,c,w=1):out.append(f'<path d="M{x} {y}L{X} {Y}" stroke="{c}" stroke-width="{w}"/>')
def dot(x,y,c):out.append(f'<circle cx="{x}" cy="{y}" r="5" fill="{c}" stroke="white" stroke-width="1"/>')
txt(36,42,'LINC03112   /   HUMAN RNA   /   GSE67528',grey,14,700)
txt(36,86,'Both RNA sections increased in all 12 donors',navy,31,700)
txt(36,119,'Each row compares neurons with stem cells from the same donor. A value of 1× means no change.',grey,17)
dot(42,157,teal);txt(56,163,'129-letter recipe',teal,17,700);dot(262,157,blue);txt(276,163,'Shared section',blue,17,700)
txt(36,204,'Donor',grey,15);txt(610,204,'Recipe',teal,15,700);txt(720,204,'Shared',blue,15,700);txt(918,204,'Recipe ÷ shared',grey,15,700,'end')
def x(n):return 122+136*math.log2(n)
for n in [1,2,4,8]:
 line(x(n),217,x(n),620,'#c8d4db');txt(x(n),204,str(n)+'×',grey,15,400,'middle')
for i,r in enumerate(rows):
 y=235+33*i;a,b,c=[float(r[k]) for k in ('recipe_fold','shared_fold','relative_fold')]
 txt(36,y+5,str(i+1).zfill(2),grey,15);line(x(a),y-3,x(b),y+3,'#C0CCD3',2);dot(x(a),y-3,teal);dot(x(b),y+3,blue)
 for v,p,color in [(a,665,teal),(b,776,blue),(c,918,navy)]:txt(p,y+5,f'{v:.2f}×',color,16,400,'end')
line(36,624,918,624,navy)
txt(36,651,'Median of the 12 individual changes',navy,17,700)
for k,p,color in [('recipe_fold',665,teal),('shared_fold',776,blue),('relative_fold',918,navy)]:txt(p,651,f'{st.median(float(r[k]) for r in rows):.2f}×',color,17,700,'end')
txt(36,692,'The last column compares the two changes for each donor. It cannot measure the share of complete RNA versions.',grey,15)
txt(36,718,'Source  ·  Recount3 RNA coverage, SRP056822. Donors are in order of relative change. The scale doubles at each step.',grey,14)
Path('donors.svg').write_text(''.join(out)+'</svg>')
