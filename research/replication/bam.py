import json,subprocess,pathlib,concurrent.futures,sys,hashlib
def get(f):
 p=pathlib.Path(f['accession']+'.bam')
 if not p.exists() or p.stat().st_size!=f['file_size']:subprocess.run(['curl','-fsSL','--max-time','240','--retry','2','-o',str(p),f['cloud_metadata']['url']],check=True)
 assert hashlib.file_digest(open(p,'rb'),'md5').hexdigest()==f['md5sum']
 print(p,'verified',flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(4) as pool:list(pool.map(get,[f for r in ['676IWT','257JBF'] for f in json.load(open('ENCSR'+r+'.json'))['files'] if f['output_type']==sys.argv[1]]))
