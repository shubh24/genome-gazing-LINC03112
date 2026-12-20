import gzip,glob,sys,json
sys.path.append('../../rna-pairs')
from fields import sub
s=json.load(open('hg19.json'))['dna'].upper()
for a,b in [(2567240,2567292),(2583844,2583900),(2584026,2584154),(2609106,2609150)]:
 assert s.find(sub(a,b))+2300001==a-81959
for f in sorted(glob.glob('*.gtf.gz')):
 with open(f+'.locus','wb') as out:
  n=0
  for line in gzip.open(f):
   if not line.startswith((b'chrX\t',b'chrY\t')):continue
   c,_,feat,a,b,d,strand,x,attr=line.split(b'\t')
   if feat!=b'exon':continue
   delta=0 if c==b'chrX' else 50000
   if int(a)<=2527240-delta and int(b)>=2484060-delta:
    out.write(line)
    if strand==b'-':n+=1
  print(f,n,flush=True)
