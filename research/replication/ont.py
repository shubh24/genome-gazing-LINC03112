import gzip,csv,json,collections,hashlib,pathlib
stats=collections.defaultdict(list)
with open('ont.locus','w') as out:
 for s in gzip.open('annotation.gff.gz','rt'):
  c,_,feat,a,b,*_=s.split('\t')
  if c not in ('chrX','chrY'):continue
  if feat=='transcript':stats[c].append(int(a))
  if int(a)<=2609200 and int(b)>=2566000:out.write(s)
print({c:(len(x),min(x),sum(i<=2781479 for i in x)) for c,x in stats.items()})
assert not pathlib.Path('ont.locus').stat().st_size
rows=list(csv.DictReader(gzip.open('raw_counts.csv.gz','rt')))
print('Counts',len(rows),list(rows[0]))
print('FASTQ bytes',sum(int(r['fastq_bytes']) for r in csv.DictReader(open('ong.tsv'),delimiter='\t')))
with open('ont_manifest.csv','w') as out:
 w=csv.writer(out);w.writerow(['url','sha256'])
 for f in ['annotation.gff.gz','raw_counts.csv.gz','isoform_classification.txt.gz','differential_transcript_usage.csv.gz']:
  w.writerow(['https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245324/suppl/GSE245324_ONT_'+f,hashlib.file_digest(open(f,'rb'),'sha256').hexdigest()])
