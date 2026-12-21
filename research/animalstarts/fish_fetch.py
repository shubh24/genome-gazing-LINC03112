"""Query precomputed zebrafish coverage in small regions only. WORK points outside Git."""
import re,collections,pathlib,subprocess,os,concurrent.futures
work=pathlib.Path(os.environ['WORK'])
url='https://trackhub2.genereg.net/DANIO-CODE/danRer11/'
def mirror(name):
 p=work/name
 if not p.exists():
  subprocess.run(['curl','-fsSL','--max-time','60','--retry','2',url+name,'-o',p],check=True)
 return p
tracks=[dict(x.strip().split(' ',1) for x in t.strip().split('\n') if ' ' in x.strip()) for t in re.split(r'\n\s+track ',mirror('trackDb.txt').read_text())]
rna=[t for t in tracks if 'bigDataUrl' in t and t.get('parent','').startswith('Track_view')]
cage=[t for t in tracks if 'bigDataUrl' in t and t.get('parent','').startswith('CAGE-seqsignalviewtrack')]
import pyBigWig,hashlib,json,time,multiprocessing
C1=33383884
C9=55649253
windows={'chr1':(C1-2000,33485934+100),'chr9':(C9-2000,55705933+100)}
def select():
 return cage+[t for t in rna if ('PRJEB12982' in t['longLabel'] or 'brain' in t['longLabel'] or 'SRA055273' in t['longLabel'])]
def run(t):
 name=t['bigDataUrl']
 out=work/(name+'.json')
 if out.exists():return name
 for attempt in range(3):
  try:
   b=pyBigWig.open(url+name)
   assert b.chroms('chr1')==59578282 and b.chroms('chr9')>55706033
   data={ch:b.intervals(ch,x,y) or [] for ch,(x,y) in windows.items()}
   b.close()
   out.write_text(json.dumps(data,sort_keys=True,separators=(',',':')))
   return name
  except Exception as e:
   print('Attempt',attempt+1,name,str(e)[:90],flush=True)
   time.sleep(2)
 raise RuntimeError(name)
if __name__=='__main__':
 for t in tracks:
  if t.get('parent','').startswith('CAGE-seqregionsviewtrack'):
   mirror(t['bigDataUrl'])

 jobs=select()
 jobs.sort(key=lambda t: '_neg' in t['bigDataUrl'])
 print('Tracks',len(jobs),flush=True)
 with multiprocessing.get_context('spawn').Pool(4) as pool:
  for i,k in enumerate(pool.imap_unordered(run,jobs)):
   if i%15==0:print(i+1,k,flush=True)
