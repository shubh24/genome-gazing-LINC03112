"""Compare short helices with two known structures. Scores are not energies."""
import csv,random,statistics
from math import dist,sqrt,cos,sin,pi
from Bio.Align import substitution_matrices

coords={}
for r in csv.DictReader(open('sites.csv')):
    coords.setdefault(r['pdb'],{}).setdefault(r['chain'],{})[int(r['number'])]=[r['residue']]+[float(r[u]) for u in 'xyz']
mat={k:int(v) for k,v in substitution_matrices.load("BLOSUM62").items()}

positives={'PLN':'MEKVQYLTRSAIRRASTIEMPQQARQKLQNLFINFCLILICLLLICIIVMLL','SLN':'MGINTRELFLNFTIVLITVILMWLLVRSYQY',
'pTUNAR':'MVITSENDEDRGGQEKESKEESVLAMLGIIGTILNLIVIIFVYIYTTL',
'MLN':'MTGKNWILISTTTPKSLEDEIVGRLLKILFVIFVDLISIIYVVITS',
'ELN':'MDQLVFKETIWNDAFWQNPWDQGGLAVIILFITAVLLLILFAIVFGLLTSTENTQCEAGEEE',
'ALN':'MEVDAPGVDGRDGLRERRGFSEGGRQNFDVRPQSGANGLPKHSYWLDLWLFILFDVVVFLFVYFLP',
'DWORF':'MAEKAGSTFSHLLVPILLLIGWIVGCIIMIYVVFS'}
others={'VAMP2':'WKNLKMMIILGVICAIILIIIIVYFST','CD4':'TPVQPMALIVLGGVAGLLLFIGLGIFFCVRCR','GYPA':'FSEPEITLIIFGVMAGVIGTILLISYGIRRLIK','EGFR':'PKIPSIATGMVGALLLLLVVALGIGLFMRRRHI','CD8A':'DFACDIYIWAPLAGTCGVLLLSLVITLYCNH','ITGA2B':'ALEERAIPIWWVLVGVLGGLLLLTILVLAMWKVGFF','ERBB2':'ASPLTSIISAVVGILLVVVLGVVFGILIKRRQQ','ITGB3':'PKGPDILVVLLSVMGAILLIGLAALLIWKLLIT','CD247':'LLDPKLCYLLDGILFIYGVILTALFLRVKFS','STX1A':'ARRKKIMIIICCVILGIVIASTVGGIFA'}
linc='MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI'

def contacts(name,thr):
 d=coords[name];off=23 if name=='4KYT' else 0
 return {i-off:[j for j,s in d['A'].items() if dist(r[1:4],s[1:4])<=thr] for i,r in d['B'].items() if 8<=i-off<=26}
def mapid(j):return j if j<=110 else j-1

kd=dict(zip('ARNDCQEGHILKMFPSTWYV',[18,-45,-35,-35,25,-35,-35,-4,-32,45,38,-39,19,28,-16,-8,-7,-9,-13,42]))
def placements(s):
 k=max(range(len(s)-18),key=lambda i:sum(kd[c] for c in s[i:i+19]))
 for start in range(max(0,k-3),min(k+4,len(s)-18)):
  for direction in (1,-1):
   yield start+1,direction,s[start:start+19][::direction]
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def minus(a,b):return tuple(x-y for x,y in zip(a,b))
def mult(a,k):return tuple(x*k for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(X,Y):
 x,y,z=X;a,b,c=Y;return y*c-z*b,z*a-x*c,x*b-y*a
def unit(x):return mult(x,1/sqrt(dot(x,x)))
def avg(X):return tuple(map(statistics.mean,zip(*X)))
def rot(v,ax,t):
 return plus(plus(mult(v,cos(t)),mult(cross(ax,v),sin(t))),mult(ax,dot(ax,v)*(1-cos(t))))
def fit(X,Y):
 x,y=avg(X),avg(Y)
 (a,b,c),(d,e,f),(g,h,i)=[[sum((u[j]-x[j])*(v[k]-y[k]) for u,v in zip(X,Y)) for k in range(3)] for j in range(3)]
 mat=[[a+e+i,f-h,g-c,b-d],[f-h,a-e-i,b+d,g+c],[g-c,b+d,e-a-i,f+h],[b-d,g+c,f+h,i-a-e]]
 q=[1,.2,.3,.4]
 peak=max(sum(map(abs,row)) for row in mat)
 for _ in range(240):q=unit([dot(v,q)+peak*m for v,m in zip(mat,q)])
 def tr(p):
  r=minus(p,x);t=mult(cross(q[1:],r),2)
  return plus(y,plus(r,plus(mult(t,q[0]),cross(q[1:],t))))
 return tr,round(sqrt(statistics.mean(dist(tr(u),v)**2 for u,v in zip(X,Y))),3)
def overlay(ref,targ):
 off=23 if ref=='4KYT' else 0
 d=coords[ref];b=coords[targ]['A']
 aa=sorted({k for v in contacts(ref,8).values() for k in v})
 trans,rms=fit([d['A'][i][1:4] for i in aa],[b[mapid(i)][1:4] for i in aa])
 pep=[trans(d['B'][off+j][1:4]) for j in range(8,27)]
 return rms,pep
def similarity(n,m):return max(0,1-abs(n-m)/max(n,m))
def patterns(ref,targ,cutoff=8):
 rms,pep=overlay(ref,targ)
 aa=coords[targ]['A']
 off=23 if ref=='4KYT' else 0
 axis=unit(minus(avg(pep[-4:]),avg(pep[:4])))
 cen=avg(pep)
 contacts0=contacts(ref,cutoff)
 out=[]
 for angle in range(0,360,30):
  for dz in [-1.5,0,1.5]:
   helix=[plus(plus(cen,mult(axis,dz)),rot(minus(p,cen),axis,angle*pi/180)) for p in pep]
   if min(dist(p,t[1:4]) for p in helix for t in aa.values())<4: continue
   weights=[sum(dist(p,t[1:4])<=cutoff for t in aa.values()) for p in helix]

   fs=[]
   for j,p in enumerate(helix):
    for k,r in aa.items():
     if dist(p,r[1:4])>cutoff:continue
     ids=[w-8 for w,vs in contacts0.items() if mapidInv(k) in vs]
     if not ids:continue
     h=min(ids,key=lambda v:dist(p,pep[v]))
     if dist(p,pep[h])<=3.8:fs.append((j,h))
   out.append((angle,dz,fs))
 return rms,out

def mapidInv(k):return k if k<=110 else k+1
def grids(targ,cutoff=8):
 grid={}
 for ref in ('4H1W','4KYT'):
  rms,out=patterns(ref,targ,cutoff)
  off=23 if ref=='4KYT' else 0
  aa=coords[ref]['B']
  grid[ref]=[(angle,dz,[(j,aa[off+h+8][0]) for j,h in fs]) for angle,dz,fs in out if fs]
 return grid
def result(grid,n,s):
 choices=[]
 for ref,g in grid.items():
  if n=={'4KYT':'PLN','4H1W':'SLN'}[ref]:continue
  denom=sum(len(v) for v in contacts(ref,8).values())
  for a,d,fs in g:
   for st,dr,seq in placements(s):
    choices.append((round(sum(mat[seq[j],t] for j,t in fs)/denom,4),ref,st,dr,a,d,len(fs)))
 return max(choices)
def runnull(t):
 grid=grids(t)
 scores={n:result(grid,n,s)[0] for n,s in {**positives,**others,'LINC':linc}.items()}
 for n,v in scores.items():
  ranks.writerow([t,n,v,sum(v>scores[u] for u in others if u!=n)])
 for n in ('PLN','SLN','MLN','pTUNAR','DWORF','LINC'):
  s=linc if n=='LINC' else positives[n]
  k=max(range(len(s)-18),key=lambda i:sum(kd[c] for c in s[i:i+19]))
  configs=set()
  for name,fs in grid.items():
   if n=={'4KYT':'PLN','4H1W':'SLN'}[name]:continue
   for angle,dz,pairs in fs:
    dm=sum(map(len,contacts(name,8).values()))
    for st,d,seg in placements(s):
     cfg=tuple(sorted((st-1+(j if d==1 else 18-j),a) for j,a in pairs))
     configs.add((dm,cfg))
  def best(s):
   return max(sum(mat[s[j],a] for j,a in cfg)/dm for dm,cfg in configs)
  obs=best(s)
  assert round(obs,4)==result(grid,n,s)[0]
  rand=random.Random(101)
  N=1000
  nulls.writerow([t,n,k+1,len(configs),round(obs,4),sum(best(s[:k]+''.join(rand.sample(s[k:k+19],19))+s[k+19:])>=obs for _ in range(N))])
with open('ranks.csv','w',newline='') as a,open('shuffles.csv','w',newline='') as b:
 ranks=csv.writer(a,lineterminator='\n')
 nulls=csv.writer(b,lineterminator='\n')
 ranks.writerow('pdb segment score comparison_segments_below'.split())
 nulls.writerow('pdb segment start configurations score at_least_as_high_in_1000'.split())
 for t in ('7BT2','6LLE','7W7W'):runnull(t)
