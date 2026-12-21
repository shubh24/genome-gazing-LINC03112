"""Mass and fragment rules for the two SERCA2 searches."""
import bisect
aa=dict(zip('ACDEFGHIKLMNPQRSTVWY',[71.037114,103.009185,115.026943,129.042593,147.068414,57.021464,137.058912,113.084064,128.094963,113.084064,131.040485,114.042927,97.052764,128.058578,156.101111,87.032028,101.047679,99.068414,186.079313,163.063329]))
proton=1.00727647
water=18.010565
targets=['MQSLISPVTK','AILVALFIFAILLILYVILWYICR','DVDCDHGI']
def variants(p):
 for cam in ([0,57.021464] if 'C' in p else [0]):
  for ox in ([0,15.994915] if 'M' in p else [0]):
   for acet in ([0,42.010565] if p.startswith(('MQ','MVIT','VIT')) else [0]):
    yield [aa[k]+(cam if k=='C' else ox if k=='M' else 0)+(acet if j==0 else 0) for j,k in enumerate(p)]

def calc(a,z,peaks,tolerance):
 matched=set();cuts=set();ions=[]
 total=sum(a)+water
 for j in range(1,len(a)):
  pre=sum(a[:j])
  for kind,v in [('b',pre),('y',total-pre)]:
   for ch in range(1,min(3,z)):
    m=v/ch+proton
    k=bisect.bisect_left(peaks,[m-tolerance])
    if k<len(peaks) and peaks[k][0]<=m+tolerance and k not in matched:
     cuts.add(j);matched.add(k);ions.append(kind+str(j if kind=='b' else len(a)-j)+'+'+str(ch))
 f=sum(peaks[k][1] for k in matched)/sum(x[1] for x in peaks)
 return round(f+len(cuts)/(len(a)-1),5),len(cuts),round(f,4),','.join(ions)
