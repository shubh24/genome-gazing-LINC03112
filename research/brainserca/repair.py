"""Retrieve exact ranges where the archive server inserted an error into a transfer."""
from pathlib import Path
import hashlib,os,csv,sys,re,subprocess as sp
D=Path(sys.argv[1])
manifest={r['file']:r for r in csv.DictReader(open('files.csv'))}
def fix(path):
 p=Path(path)
 target=p.with_suffix('.mgf')
 r=manifest[target.name]
 data=bytearray(p.read_bytes())
 assert len(data)==int(r['bytes'])
 assert hashlib.sha1(data).hexdigest()!=r['sha1']
 patches=list(re.finditer(rb'<Error><Code>ConnectionClosedException</Code>.*?</Error>',data))
 assert patches
 for match in patches:
  i,j=match.span()
  print(target.name,i,j-1,flush=True)
  response=sp.check_output(['curl','-fsSL','--retry','8','--retry-all-errors','--range',f'{i}-{j-1}','--max-filesize',str(j-i),r['url']])
  assert len(response)==j-i
  data[i:j]=response
 assert hashlib.sha1(data).hexdigest()==r['sha1'],p
 temp=target.with_suffix('.verified')
 temp.write_bytes(data)
 if p==target:
  os.replace(temp,target)
 elif not target.exists():
  try:os.link(temp,target)
  except FileExistsError:pass
  if target.exists() and target.samefile(temp):temp.unlink()
 print(target.name,'verified',flush=True)
if __name__=='__main__':
 for name in sys.argv[2:]:fix(D/name)
