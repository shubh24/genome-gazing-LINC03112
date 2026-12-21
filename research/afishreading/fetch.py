"""Download published Zv9 tracks and reference tables to a user-specified directory."""
import concurrent.futures, csv, hashlib, json, pathlib, subprocess, sys

WORK=pathlib.Path(sys.argv[1])
WORK.mkdir(exist_ok=True)
A={'chr1':33383884,'chr9':55649253}  # danRer11, zero based
STAGES=['2-4Cell','256Cell','1KCell','Dome','Shield','Bud','28hpf','5dpf']
UCSC='https://hgdownload.soe.ucsc.edu/goldenPath/'
GEO='https://ftp.ncbi.nlm.nih.gov/geo/'
URLS={
 'danRer7.ref.gz':UCSC+'danRer7/database/refGene.txt.gz',
 'danRer11.ref.gz':UCSC+'danRer11/database/ncbiRefSeq.txt.gz',
 'md5':UCSC+'danRer7/bigZips/md5sum.txt',
 'lift.gz':UCSC+'danRer11/liftOver/danRer11ToDanRer7.over.chain.gz',
 'orfs.gz':GEO+'series/GSE53nnn/GSE53693/suppl/GSE53693_allinfo_final_ORFs.txt.gz',
 'danRer7.2bit':UCSC+'danRer7/bigZips/danRer7.2bit',
 'Zv9.73.gtf.gz':'https://ftp.ensembl.org/pub/release-73/gtf/danio_rerio/Danio_rerio.Zv9.73.gtf.gz',
 'zv9_lnc.gz':GEO+'series/GSE46nnn/GSE46512/suppl/GSE46512_zv9_lncLoci.gtf.gz',
}
for c,x in A.items():
 URLS[c+'.json']=f'https://api.genome.ucsc.edu/getData/sequence?genome=danRer11;chrom={c};start={x-457};end={x+166}'
for i,s in reversed(list(enumerate(STAGES))):
 sample=f'GSM{1131530+i}'
 for strand in ('fwd','rev'):
  suffix=s+'_'+strand+'.bw'
  URLS[suffix]=f'{GEO}samples/GSM1131nnn/{sample}/suppl/{sample}_20120724_RPF-Seq_{suffix}'

def get(item):
 key,url=item
 out=WORK/key
 if not out.is_file():
  tmp=WORK/(key+'.part')
  result=subprocess.run(['curl','-fsSL','--retry','2','--connect-timeout','12','--max-time','300',
                  '--max-filesize','385000000','-o',str(tmp),url])
  if result.returncode:
   print('FAILED',key,flush=True)
   return [key,url,'','']
  tmp.replace(out)
 if key.endswith('json'):
  dna=json.loads(out.read_text())['dna'].upper().encode()
  n,dig=len(dna),hashlib.sha256(dna).hexdigest()
 else:
  n=out.stat().st_size
  with out.open('rb') as f: dig=hashlib.file_digest(f,'sha256').hexdigest()
 print(key,n,flush=True)
 return [key,url,n,dig]

if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as p:
  rows=list(p.map(get,URLS.items()))
 with open('sources.csv','w',newline='') as f:
  w=csv.writer(f,lineterminator='\n')
  w.writerow('file url bytes_or_DNA_letters sha256'.split())
  w.writerows(rows)
