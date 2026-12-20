import csv,sys,json,gzip,hashlib,re,pathlib
sys.path.append('../../rna-pairs')
from fields import sub
sha={x['path']:x['sha'] for x in json.load(open('orgtree.json'))['tree']}
for name,repo in [('organoid.gtf.gz','OUTPUT/all.collapse.sorted.filtered.final.gtf.gz'),('organoid.tsv.gz','OUTPUT/all.collapse.sorted_RulesFilter_result_classification.Isoform.FL2.txt.gz')]:
 b=pathlib.Path(name).read_bytes()
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==sha[repo]
y=json.load(open('hg38Y.json'))['dna'].upper()
assert sub(2584026,2584260)==y[225:460]
exons={}
with open('org.locus','w') as out:
 for l in gzip.open('organoid.gtf.gz','rt'):
  c,_,feat,a,b,_,d,_,att=l.split('\t')
  if c not in ['chrX','chrY'] or int(a)>2609200 or int(b)<2566000:continue
  out.write(l)
  if feat=='exon' and d=='-':
   t=re.search('transcript_id "([^"]+)"',att)[1]
   exons.setdefault(t,[]).append((int(a),int(b)))
with open('organoid.csv','w') as out:
 w=csv.writer(out);w.writerow(['id','chrom','FL','first_start','first_end','complete_A_span','complete_B_span'])
 for r in csv.DictReader(gzip.open('organoid.tsv.gz','rt'),delimiter='\t'):
  t=r['isoform']
  if t not in exons:continue
  (x,y),(a,b)=sorted(exons[t])
  assert y==2567292 and a==2583844
  w.writerow([t,r['chrom'],r['FL'],a,b,b>=2584154,b>=2584260])
