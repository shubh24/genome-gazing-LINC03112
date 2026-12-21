"""Apply the same rules to the second study. The P-site offset is already applied."""
from tracks import *
p='second_'
ribo=(WORK/'g11_48h_fwd.bw',WORK/'g11_48h_rev.bw')
rna=(WORK/'g11_rna_fwd.bw',WORK/'g11_rna_rev.bw')
summarize({'48h':ribo},'danRer11',A,p)
def starts(db,fn):
 target,controls=ref(db)
 starts=[]
 for train in (True,False):
  count=0
  heights=defaultdict(list)
  last=defaultdict(int)
  with pyBigWig.open(str(fn)) as bw:
   for c,cds in controls:
    if not split(train,c): continue
    x,y=cds[0]
    if y-x<90 or x<last[c]: continue
    last[c]=y
    count+=1
    for j,h in signal(bw,c,x-18,x+30,x):
     heights[j].append(h)
  for j in range(-18,30):
   starts.append([db,'training' if train else 'validation',count,j,len(heights[j]),sum(heights[j])])
 return starts
save('starts','assembly partition regions relative_to_start sites sum',
     starts('danRer7',WORK/'5dpf_fwd.bw')+starts('danRer11',ribo[0]))
rows=[]
for strand,path in zip(('fwd','rev'),rna):
 with pyBigWig.open(str(path)) as bw:
  for c,x in A.items():
   vals=signal(bw,c,x-250,x+166,x)
   for tag,l,r in [('before',-180 if c=='chr1' else -194,0),('A',0,126),('stop',126,129),('after',129,165)]:
    a=[h for j,h in vals if l<=j<r]
    rows.append([strand,c,tag,l,r-1,len(a),sum(a)])
  if strand=='fwd':
   D,L=downstream(bw,ref('danRer11')[0])
   rows.append([strand,'dhrsx','coding_and_stop',0,L-1,len(D),sum(h for j,h in D)])
save('second_rna','strand chrom region first last sites signal',rows)
