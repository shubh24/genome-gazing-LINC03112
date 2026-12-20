import csv,json,hashlib,subprocess as sp,shutil,os,time,fcntl,datetime
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
ids=['SRR5680914','SRR5680917','SRR5680918','SRR5680922']
db={r['run_accession']:r for r in csv.DictReader(open('expected.tsv'),delimiter='\t')}
ref=json.load(open('region.json'))['dna'].upper().translate(str.maketrans('ACTG','TGAC'))[::-1]
def log(*args):print(datetime.datetime.now().isoformat(timespec='seconds'),*args,flush=True)
def download(id,info):
 part=Path(id+'.part');final=Path(id);size=info['size']
 assert not part.is_symlink() and not final.is_symlink()
 if not final.exists():
  if id in ids[:2] and part.exists():
   last=part.stat().st_size;changed=time.monotonic()
   while last<size:
    time.sleep(10);now=part.stat().st_size
    if now!=last:changed=time.monotonic();last=now
    if time.monotonic()-changed>360 and sp.run(['pgrep','-f','^.*curl .*sra-pub-run-odp.*'+id],stdout=sp.DEVNULL).returncode==1:break
  for attempt in range(15):
   n=part.stat().st_size if part.exists() else 0
   if n==size:break
   assert n<size
   if shutil.disk_usage('.').free<size-n+2*1024**3:
    log(id,'waiting for free space',size-n+2*1024**3,'bytes needed')
    for _ in range(720):
     if shutil.disk_usage('.').free>=size-n+2*1024**3:break
     time.sleep(60)
    else:raise RuntimeError('Insufficient free space')
   log(id,'downloading',n,'of',size)
   result=sp.run(['curl','-fsSL','--connect-timeout','30','--speed-time','180','--speed-limit','5000','-C','-','-o',str(part),'https://sra-pub-run-odp.s3.amazonaws.com/sra/'+id+'/'+id])
   if result.returncode:time.sleep(10)
  assert part.stat().st_size==size
  part.rename(final)
 assert final.stat().st_size==size
 with final.open('rb') as f:digest=hashlib.file_digest(f,'md5').hexdigest()
 if digest!=info['md5']:raise RuntimeError('Checksum mismatch. Retained archive.')
 log(id,'verified',digest)
 return final
def process(id):
 info=json.load(open(id+'.json'))['result'][0]['files'][0]
 assert info['name']==id
 d=Path(id+'-results');d.mkdir(exist_ok=True)
 if (d/'verified.json').exists():return
 p=download(id,info);st=p.stat()
 vdb='./vdb-dump'
 log(id,'scanning')
 hits=d/'candidates.tsv'
 with (d/'status.txt').open('w') as status,hits.open('w') as out:
  producer=sp.Popen([vdb,str(p.resolve()),'-C','READ','-f','tab'],stdout=sp.PIPE)
  result=sp.run(['./screen',ref],stdin=producer.stdout,stdout=out,stderr=status)
  producer.stdout.close()
  if producer.wait()!=0 or result.returncode:raise RuntimeError('Incomplete scan')
 count=int(db[id]['read_count'])
 assert (d/'status.txt').read_text().splitlines()[-1]=='total '+str(count)
 rows=[l.split() for l in hits.read_text().splitlines()]
 assert len(set(t[0] for t in rows))==len(rows)
 for i in range(0,len(rows),100):
  batch=rows[i:i+100]
  check=sp.check_output([vdb,str(p.resolve()),'-C','READ','-R',','.join(x[0] for x in batch),'-f','tab'],text=True)
  assert check.splitlines()==[x[2] for x in batch]
 unique=set();covered=set();internal=[]
 with (d/'matches.csv').open('w') as out:
  w=csv.writer(out);w.writerow(['record','offset','longest_exact_internal','spans_codon35'])
  for n,start,s in rows:
   start=int(start);unique.add(s)
   mask=''.join('1' if 0<=start+i<129 and c==ref[60+start+i] else '0' for i,c in enumerate(s))
   length=max(map(len,mask.split('0')))
   spans=any(start+i<=102 and start+i+21>=105 and mask[i:i+21]=='1'*21 for i in range(31))
   if spans:covered.add(s)
   if length>=21:internal.append(s)
   w.writerow([n,start,length,spans])
 summary=dict(run=id,sample=db[id]['sample_title'],archive_md5=info['md5'],reads=count,hits=len(rows),distinct=len(unique),internal=len(internal),internal_distinct=len(set(internal)),distinct_per_100M=len(set(internal))*1e8/count,distinct_spanning35=len(covered),matches_sha256=hashlib.sha256(hits.read_bytes()).hexdigest())
 temp=d/'verified.tmp';temp.write_text(json.dumps(summary,indent=2)+'\n')
 assert json.loads(temp.read_text())==summary and p.stat().st_ino==st.st_ino and p.stat().st_mtime_ns==st.st_mtime_ns
 temp.rename(d/'verified.json')
 log(id,'verified results',summary)
 assert p.name in ids and not p.is_symlink() and p.parent==Path('.')
 p.unlink()
 log(id,'removed verified temporary archive')
if __name__=='__main__':
 lock=open('queue.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 sp.run(['python3','check.py'],check=True)
 log('Queue started',ids)
 for id in ids:
  try:process(id)
  except Exception as e:
   log(id,'failed',repr(e));continue
 log('Queue ended. Verified runs:',[i for i in ids if Path(i+'-results/verified.json').exists()])
