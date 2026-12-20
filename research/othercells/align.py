from pathlib import Path
import csv,ctypes,sys,collections
g=Path('../mouse/window.txt').read_text()
ref=g[3000:3129]
assert ref.startswith('ATG') and ref.endswith('TGA')
alt=Path('alt.txt').read_text()
probes={'A':ref,'late':g[4100:4229],'join1a':g[3122:3172]+g[3772:3822],'join1b':g[3122:3172]+g[3776:3826],'join2':g[3845:3895]+g[4078:4128],'alt':alt}
sw=ctypes.CDLL('./longalign.dylib').alignx
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def align(ref,s):
 a=(ctypes.c_int*6)()
 score=sw(ref.encode(),s.encode(),a)
 l,h,i,j,m,n=a
 return (score,l,h,i,j,m,n,round(m/max(1,n),4))
def screen(s):
 out=[]
 for strand,t in [('+',s),('-',rc(s))]:
  for k,r in probes.items():
   if not any(r[j:j+10] in t for j in range(0,len(r)-9,4)):continue
   z=align(r,t);score,l,h,i,j,m,n,q=z
   if q<0.75 or h-l<55:continue
   if k.startswith('join') and (l>26 or h<74):continue
   out.append([strand,k,*z])
 return out
if __name__=='__main__':
 for id in sys.argv[1:]:
  with open(id+'.align.csv','w') as out:
   w=csv.writer(out);w.writerow('record direction target score start end read_start read_end matches columns identity'.split())
   for line in open(id+'.hits'):
    n,a,b,s=line.split()
    for row in screen(s):w.writerow([n,*row])
  print(id,collections.Counter(x['target'] for x in csv.DictReader(open(id+'.align.csv'))),flush=True)
