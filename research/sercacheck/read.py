"""Range reader for the three specified PXD002815 files only."""
import concurrent.futures as cf
import urllib.request as url
import time,sys,json,hashlib,csv
from pathlib import Path
cache=Path(sys.argv[1])
cache.mkdir(exist_ok=True,parents=True)
dirp='https://ftp.pride.ebi.ac.uk/pride/data/archive/2015/10/PXD002815/'
def retry(f,*args):
 for k in range(14):
  try:return f(*args)
  except Exception as e:
   if k==13:raise
   time.sleep(0.4*(k+1))
import struct as st
urls=[dirp+'MCP_ky_0003919_'+n+'_JBA.RAW' for n in ['0031_05','0113_15','0114_25']]
def block(u,a,b):
 def do():
  with url.urlopen(url.Request(u,headers={'Range':f'bytes={a}-{b-1}','User-Agent':'Mozilla/5.0'}),timeout=100) as resp:
   if resp.status!=206:raise ValueError(str(resp.status)+str(resp.headers)[:150])
   c=resp.headers['Content-Range']
   if not c.startswith('bytes '+str(a)+'-'):raise ValueError(c)
   data=resp.read(b-a)
   if len(data)!=b-a or b'<Error>' in data:raise ValueError((c,len(data)))
   return data
 path=cache/(u.split('/')[-1]+f'.{a}.{b}')
 if not path.exists():
  tmp=path.with_suffix(path.suffix+'.tmp')
  tmp.write_bytes(retry(do))
  tmp.replace(path)
 data=path.read_bytes()
 assert len(data)==b-a and b'<Error>' not in data
 return data
def ui(data,i):return st.unpack_from('<I',data,i)[0]
def dbl(data,i):return st.unpack_from('<d',data,i)[0]

# The scan count and byte offsets for the index, events and parameters
# come from the run headers at bytes 522090048, 591583300 and 567821948.
# Index records have 72 bytes. The parameter records have 279 bytes.

rawmeta=[(18867,527373522,528731946,532538482),(19325,596938996,598330396,602221132),(19471,573178006,574579918,578500878)]
aa=dict(zip('ACDEFGHIKLMNPQRSTVWY',[71.037114,103.009185,115.026943,129.042593,147.068414,57.021464,137.058912,113.084064,128.094963,113.084064,131.040485,114.042927,97.052764,128.058578,156.101111,87.032028,101.047679,99.068414,186.079313,163.063329]))
proton=1.00727647
water=18.010565
targets=['MQSLISPVTK','AILVALFIFAILLILYVILWYICR','DVDCDHGI']
def variants(p):
 for cam in ([0,57.021464] if 'C' in p else [0]):
  for ox in ([0,15.994915] if 'M' in p else [0]):
   for acet in ([0,42.010565] if p.startswith(('MQ','MVIT','VIT')) else [0]):
    yield [aa[k]+(cam if k=='C' else ox if k=='M' else 0)+(acet if j==0 else 0) for j,k in enumerate(p)]
def scan(i):
 n,idx,start,end=rawmeta[i]
 b=block(urls[i],idx,end);params=block(urls[i],end,end+279*n)
 base=start-idx;pos=base+4
 print(i,'counts',n,ui(b,base),len(b),flush=True)
 assert base==72*n
 rows=[]
 for k in range(n):
  nr=ui(b,pos+128)
  assert nr<2,(k,nr,pos,b[base:base+20])
  co=ui(b,pos+152+32*nr)
  assert co<10,(k,nr,co,pos)
  if nr:
   mz=dbl(b,pos+132)
   z=st.unpack_from("<H",params,k*279+21)[0]; mzp=dbl(params,k*279+23)
   entry=st.unpack_from('<IIHHIII6d',b,72*k)
   assert 100<mz<5000,(k,mz)
   rows.append((k+1,mz,entry[0]+32932, entry[6]*4,round(entry[10],5),round(entry[7],2),z,mzp))
  pos+=164+32*nr+8*co
 print(i,'finished',len(rows),pos-len(b),rows[0],rows[-1],flush=True)
 assert pos==len(b)
 return rows
def matches(p,rows,ppm=25,iso=range(3)):
 for a in variants(p):
  m=sum(a)+water
  for z in range(1,6):
   for isotope in iso:
    pred=(m+isotope*1.003355)/z+proton
    if 200<pred<2200:
     for r in rows:
      err=(r[1]/pred-1)*1e6
      if abs(err)<ppm:yield (p,round(m,4),z,isotope,round(err,2),r)

from collections import Counter
controls='WGSNELPAEEGK TLLELVIEQFEDLLVR NAENAIEALK DIVPGDIVEIAVGDK VDQSILTGESVSVIK HTDPVPDPR LDEFGEQLSK EFTLEFSR GAPEGVIDR EWGSGSDTLR IEVASSVK IGIFGQDEDVTSK EFDELSPSAQR EPLISGWLFFR NYLEQPGK'.split()
def readone(w):
 i,h=w
 n,mz,offset,size,base,t,charge,mzp=h[-1]
 a=block(urls[i],offset,offset+size//4)
 j=40+4*ui(a,4)
 count=ui(a,j)
 assert j+4+8*count<=len(a),(size,j,count)
 pairs=sorted(st.iter_unpack('<ff',a[j+4:j+4+8*count]),key=lambda x:-x[1])
 assert abs(pairs[0][0]-base)<0.05,(pairs[0],base,n)
 return (i,h,[[round(x,4),round(1000*y/pairs[0][1],2)] for x,y in pairs[:50]])

tunar=['MVITSENDEDR','VITSENDEDR','EESVLAMLGIIGTILNLIVIIFVYIYTTL']
def hits(i):
 rows=scan(i)
 a=[h for p in targets+tunar for h in matches(p,rows,20) if h[2]==h[-1][-2] or h[-1][-2]==0]
 c=[h for p in controls for h in matches(p,rows,8,[0]) if h[2]==h[-1][-2]]
 c=sorted(c,key=lambda h:abs(h[4]))
 print(i,'target',Counter(v[0] for v in a),'controls',len(c),flush=True)
 return len(rows),[(i,h) for h in a+c[:4]]
with cf.ThreadPoolExecutor(3) as pool:
 groups=list(pool.map(hits,range(3)))
work=[w for n,l in groups for w in l]
assert len(set((i,h[-1][0]) for i,h in work))==len(work)
with cf.ThreadPoolExecutor(2) as pool:
 data=list(pool.map(readone,work))
(cache/'samples.json').write_text(json.dumps(data))
expected={r['url']:r['combined_sha256'] for r in csv.DictReader(open('files.csv'))} if Path('files.csv').exists() else {}
with open('files.csv.tmp','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow(['file','url','spectra','measurements_examined','blocks','combined_sha256'])
 for i,(n,l) in enumerate(groups):
  raw=sorted(cache.glob(urls[i].split('/')[-1]+'.*.*'))
  assert len(raw)==2+len(l)
  digest=hashlib.sha256(b''.join(r.read_bytes() for r in raw)).hexdigest()
  if expected:assert digest==expected[urls[i]]
  w.writerow([i+1,urls[i],n,len(l),len(raw),digest])
Path('files.csv.tmp').replace('files.csv')
