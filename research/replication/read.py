import sys,json,csv,hashlib,pathlib
sys.path[:0]=['lib','../../rna-pairs']
import pysam
from fields import sub,rc
def getins(r):
 pos=r.reference_start
 gaps=[]
 for c,n in r.cigartuples:
  if c==3:gaps.append((pos+1,pos+n))
  if c in (0,2,3,7,8):pos+=n
 return gaps
def aligned(r,a,b):
 q=[r.query_sequence[i] for i,j in r.get_aligned_pairs() if i is not None and j is not None and a-1<=j<b]
 return len(q),int(sub(a,b) in r.query_sequence)
with open(sys.argv[1]+'.csv','w') as h:
 w=csv.writer(h);w.writerow(['stage','run','read','chr','start','end','strand','mapq','junctions','An','Aexact','Bn','Bexact'])
 for r,stage in [('676IWT','iPSC'),('257JBF','neuron')]:
  for f in json.load(open('ENCSR'+r+'.json'))['files']:
   if f['output_type']!=sys.argv[1].replace('_',' '):continue
   path=pathlib.Path(f['accession']+'.bam')
   assert hashlib.file_digest(path.open('rb'),'md5').hexdigest()==f['md5sum']
   count=0
   for a in pysam.AlignmentFile(str(path),threads=3):
    if a.is_unmapped or a.is_secondary or a.is_supplementary:continue
    count+=1
    if a.reference_name not in ['chrX','chrY'] or a.reference_end<2566028 or a.reference_start>2609200:continue
    row=[stage,f['accession'],a.query_name,a.reference_name,a.reference_start+1,a.reference_end,'-' if a.is_reverse else '+',a.mapping_quality,'|'.join(str(x)+'-'+str(y) for x,y in getins(a)),*aligned(a,2584026,2584154),*aligned(a,2584039,2584260)]
    w.writerow(row)
   print(stage,path,count,flush=True)
