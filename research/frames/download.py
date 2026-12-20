import subprocess,concurrent.futures,pathlib
def grab(i):
 r='SRR56809'+str(i)
 p=pathlib.Path(r+'.prefix.gz')
 if p.exists() and p.stat().st_size==48000000:return
 url=f'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR568/00{i%10}/{r}/{r}.fastq.gz'
 subprocess.run(['curl','-fLsS','--max-filesize','48000000','-r','0-47999999','--retry-all-errors','--retry','5','-o',str(p),url],check=True)
 assert p.stat().st_size==48000000
 print(r,flush=True)
with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(grab,[13,14,17,18,21,22]))
