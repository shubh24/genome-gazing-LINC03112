from stream import *
def fetch(url,start,end):
 for i in range(5):
  p=subprocess.run(['curl','-fsSL','--max-time','400','--max-filesize',str(end-start+1),'-r',f'{start}-{end}',url],stdout=subprocess.PIPE)
  if p.returncode==0 and len(p.stdout)==end-start+1:return p.stdout
  time.sleep(2)
 raise ValueError((url,start,end))
def index(r):
 name=r['fileName'];size=r['fileSizeBytes'];u=next(v['value'] for v in r['publicFileLocations'] if v['value'].startswith('ftp://')).replace('ftp://','https://')
 f=Path(name+'.idx')
 if not f.exists():
  tail=fetch(u,size-4000000,size-1)
  offsets=[(int(x),int(y)) for x,y in re.findall(b'<offset id="(\\d+)">(\\d+)</offset>',tail)]
  assert all(x==i+1 for i,(x,y) in enumerate(offsets)) and len(offsets)>40000
  f.write_text(json.dumps([y for x,y in offsets]+[int(re.search(b'<indexOffset>(\\d+)',tail)[1])]))
 return name,size,u,json.loads(f.read_text())
def run(r):
 name,size,u,offsets=index(r)
 def chunk(a,b):
  raw=fetch(u,offsets[a],offsets[b]-1)
  found=[];ms2=0;count=0;active=False
  for l in raw.splitlines():
   if b'<scan ' in l:
    idx=int(l.split(b'num="')[1].split(b'"')[0]);count+=1;assert idx==a+count
    active=b'msLevel="2"' in l
    if active:ms2+=1
   elif active and b'<precursorMz ' in l:
    z=int(l.split(b'precursorCharge="')[1].split(b'"')[0]) if b'precursorCharge=' in l else 0
    mz=float(l.split(b'>')[1].split(b'<')[0])
    candidates=list(target(mz,z));active=bool(candidates)
   elif active and b'<peaks ' in l:
    assert b'precision="32"' in l and b'byteOrder="network"' in l and b'compressionType="none"' in l
    found.append([idx,z,mz,candidates,l.split(b'>')[1].split(b'<')[0].decode()]);active=False
  assert count==b-a
  return found,ms2,hashlib.sha256(raw).hexdigest()
 final=Path(name+'.jsonl')
 if final.exists():return
 partial=Path(name+'.prefix')
 if not partial.exists():
  files=[t for t in (Path(name+'.tmp'),Path(name+'.retry')) if t.exists()]
  if files:
   x=max(files,key=lambda t:t.stat().st_size)
   l=[json.loads(line) for line in open(x) if line.endswith('\n')]
  else:l=[]
  partial.write_text(json.dumps(l))
 l=json.loads(partial.read_text())
 n=len(offsets)-1
 cut=max(0,l[-1][0]-1000) if l else 0
 output=[x for x in l if x[0]<=cut]
 checks=[]
 for a in range(cut,n,3500):
  b=min(n,a+3500)
  save=Path(f'{name}.{a}.part.json')
  if not save.exists():
   info=chunk(a,b)
   save.write_text(json.dumps(info))
  rows,m,h=json.loads(save.read_text())
  if a==cut and l:
   assert [x for x in rows if x[0]<=l[-1][0]]==[x for x in l if x[0]>cut]
  output.extend(rows);checks.append((a+1,b,m,h))
  print(name,a+1,b,n,len(output),flush=True)
 final.write_text(''.join(json.dumps(x)+'\n' for x in output))
 Path(name+'.ranges').write_text(json.dumps(dict(prefix_scans=cut,n=n,checks=checks,hits=len(output))))
if __name__=='__main__':
 import sys
 with concurrent.futures.ThreadPoolExecutor(12) as pool:
  list(pool.map(index if 'index' in sys.argv else run,[r for r in json.load(open('files.json')) if r['fileName'].endswith('mzXML')]))
