import csv,base64,struct,subprocess,json,hashlib,concurrent.futures,re,gzip,math,bisect,time
from pathlib import Path
mass=dict(zip("ARNDCEQGHILKMFPSTWYV",[71.037114,156.101111,114.042927,115.026943,103.009185+57.021464,129.042593,128.058578,57.021464,137.058912,113.084064,113.084064,128.094963+229.162932,131.040485,147.068414,97.052764,87.032028,101.047679,186.079313,163.063329,99.068414]))
mass['m']=mass['M']+15.994915
T=229.162932;H=1.007276;W=18.010565
pep={}
for r in open('../peptide/findings.txt'):
 if r[0:2] in ['A ','B ']:
  lab,s,n,_=r.split()
  if int(n)>=7:pep[s]=lab
for x in gzip.open('../peptide/human.fasta.gz','rt').read().split('>sp|')[1:]:
 k=x.split('|')[0]
 if k in ('O75964','P56134','P56385','P60709','P04406'):
  for s in re.split('(?<=[RK])(?!P)',''.join(x.splitlines()[1:])):
   if 8<=len(s)<=24:pep[s]=k
for s,label in list(pep.items()):
 if 'M' in s:pep[s.replace('M','m')]=label
masses=sorted((sum(mass[z] for z in s)+T+W,s) for s in pep)
def target(mz,z):
 m=(mz-H)*z
 for iso in [0,1,2]:
  x=m-iso*1.003355
  for q,s in masses[bisect.bisect_left(masses,(x*0.999949,'')):]:
   if q>x*1.000051:break
   ppm=(x/q-1)*1e6
   if abs(ppm)<=50:yield s,iso,round(ppm,3)
def scan(r):
 name=r['fileName'];a=Path(name+'.jsonl');u=next(v['value'] for v in r['publicFileLocations'] if v['value'].startswith('ftp://')).replace('ftp://','https://')
 if a.exists():return
 for trial in range(3):
  p=subprocess.Popen(['curl','-fsSL','--max-time','800','--speed-limit','3000','--speed-time','55',u],stdout=subprocess.PIPE)
  sha=hashlib.sha256();size=count=ms2=hits=0;active=False
  with open(name+'.tmp','w') as out:
   for l in p.stdout:
    sha.update(l);size+=len(l)
    if b'<scan ' in l:
     count+=1;active=b'msLevel="2"' in l
     if active:ms2+=1;idx=int(l.split(b'num="')[1].split(b'"')[0])
    elif b'<msRun ' in l:expect=int(l.split(b'scanCount="')[1].split(b'"')[0])
    elif active and b'<precursorMz ' in l:
     z=int(l.split(b'precursorCharge="')[1].split(b'"')[0]) if b'precursorCharge=' in l else 0
     mz=float(l.split(b'>')[1].split(b'<')[0])
     candidates=list(target(mz,z));active=bool(candidates)
    elif active and b'<peaks ' in l:
     assert b'precision="32"' in l and b'byteOrder="network"' in l and b'compressionType="none"' in l
     hits+=1;print(json.dumps([idx,z,mz,candidates,l.split(b'>')[1].split(b'<')[0].decode()]),file=out);active=False
  if p.wait()==0 and size==r['fileSizeBytes'] and count==expect:
   Path(name+'.tmp').rename(a);record=[name,size,sha.hexdigest(),count,ms2,hits];Path(name+'.audit').write_text(json.dumps(record));print(record,flush=True);return
  print(name,'retry',size,flush=True);time.sleep(3)
 raise ValueError(name)
if __name__=='__main__':
 print(pep,flush=True)
 with concurrent.futures.ThreadPoolExecutor(5) as pool:
  list(pool.map(scan,[r for r in json.load(open('files.json')) if r['fileName'].endswith('mzXML')]))
