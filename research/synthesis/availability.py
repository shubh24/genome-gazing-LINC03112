"""Check what two public summaries can establish without the original reads."""
import csv,gzip,hashlib,sys,tarfile,re
from pathlib import Path
from collections import Counter

root=Path(sys.argv[1])
def verify(name,h):
    p=root/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return p

gtf=verify('frac.gtf.gz','1d8fbf0b298c16ac65ce69208b4f46316e8c3f2bd35695854eb25ad1a0c852ec')
totals=Counter()
models=[]
overlap=0
with gzip.open(gtf,'rt') as f:
    for line in f:
        if line.startswith('#'):
            continue
        chrom,source,feat,a,b,score,strand,frame,labels=line.rstrip().split('\t')
        totals[feat]+=1
        a,b=int(a),int(b)
        if chrom not in ('chrX','chrY'):
            continue
        if feat=='exon' and a<=2584154 and b>=2584026:
            overlap+=1
        if 'ENSG00000289007' in labels or 'LINC03112' in labels:
            id=re.search('transcript_id "([^"]+)"',labels)[1]
            models.append([id,feat,chrom,strand,a,b,int(feat=='exon' and a<=2584026 and b>=2584154)])
assert totals['transcript']==19972 and overlap==0
assert [m[0] for m in models if m[1]=='transcript']==['TCONS_00029419']
with open('model.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('id feature chrom strand start end exon_covers_A'.split())
    w.writerows(models)

tar=verify('initiation.tar','cf613287f0b9b7b45b73fc7b8f26f6173488763e1f7ca23571659b674267b7f2')
files=[]
with tarfile.open(tar) as tf:
    for obj in tf:
        if not obj.isfile():
            continue
        lines=gzip.decompress(tf.extractfile(obj).read()).decode().splitlines()
        assert all(len(row.split('\t'))==2 and row.split('\t')[1].isdigit() for row in lines)
        count=sum(row.startswith('lnckb.') for row in lines)
        assert all(row.startswith(('lnckb.','__')) for row in lines)
        files.append([obj.name.split('_')[0],'Ribo' if '_Ribo_' in obj.name else 'RNA',len(lines),count])
assert len(files)==24
with open('tables.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('sample type rows lnckb'.split())
    w.writerows(sorted(files))
print('GSE244655',totals,'overlapping exons',overlap)
print('GSE180240',Counter((r[1],r[2],r[3]) for r in files))
