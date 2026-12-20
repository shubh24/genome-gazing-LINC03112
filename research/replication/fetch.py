import subprocess,pathlib,concurrent.futures,hashlib,json
sha={x['path']:x['sha'] for x in json.load(open('tree.json'))['tree']}
def grab(p):
 f=pathlib.Path(p).name
 if not pathlib.Path(f).exists():subprocess.run(['curl','-fsSL','--retry','2','-o',f,'https://raw.githubusercontent.com/gandallab/Dev_Brain_IsoSeq/main/'+p],check=True)
 b=pathlib.Path(f).read_bytes()
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==sha[p]
 print(f,'verified',flush=True)
if __name__=='__main__':
 import sys
 with concurrent.futures.ThreadPoolExecutor(4) as pool:list(pool.map(grab,sys.argv[1:]))
