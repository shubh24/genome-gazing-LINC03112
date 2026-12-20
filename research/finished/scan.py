"""Compare two predicted sequences against public small ORF catalogs."""
import csv,sys,hashlib,subprocess,tempfile
from pathlib import Path
tmp=tempfile.TemporaryDirectory()
base=Path(sys.argv[1] if len(sys.argv)>1 else tmp.name)
sources=[]
def retrieve(name,url):
    path=base/('linc-'+name)
    if not path.exists():subprocess.run(['curl','-fsSL','--retry','4','--retry-all-errors',url,'-o',str(path)],check=True)
    sources.append([name,url,hashlib.file_digest(path.open('rb'),'sha256').hexdigest()])
    return path.read_text()
def save(file,head,rows):
    with open(file+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(rows)
a=''.join(r.split()[1] for r in open('../peptide/findings.txt') if r.startswith('A '))
b=next(r['predicted_if_ATG_and_stop'] for r in csv.DictReader(open('../evolution/frames.csv')) if r['assembly']=='hg38')
assert len(a)==42 and len(b)==73
def norm(seq):return seq.upper().replace('I','L')
def windows(seq):return {norm(seq[i:i+8]) for i in range(len(seq)-7)}
queries={k:windows(s) for k,s in [('A',a),('B',b)]}
def parse(data):
    for chunk in data.split('>')[1:]:
        h,*lines=chunk.splitlines()
        yield h.split()[0],''.join(lines).upper().rstrip('*')
prefix='https://ftp.ebi.ac.uk/pub/databases/gencode/riboseq_orfs/'
results=[];hits=[];support=set()
for kind in ['all','peptideins','primary','comprehensive','Broad']:
    name='Ribo-seq_ORFs.'+kind+'.faa'
    if kind=='Broad':
        data=retrieve('nuORF.fa','https://proteomics.broadinstitute.org/nuORFdb/nuORFdb_v1.2/PA_nuORFdb_v1.2_protein.fasta')
    else:
        data=retrieve(name,prefix+('phase1/' if kind in ('all','peptideins') else 'phase2/')+name)
    aa=list(parse(data));assert len(aa)>0
    if kind=='all':support={s for h,s in aa}
    if kind=='peptideins':print('positive overlap',sum(s in support for h,s in aa))
    counts={k:[0,0,0,0] for k in queries}
    for h,s in aa:
        w=windows(s)
        for k,t in [('A',a),('B',b)]:
            q=counts[k]
            q[0]+=int(t in s)
            q[1]+=int(norm(t) in norm(s))
            q[2]+=int(norm(t[-8:]) in w)
            m=sorted(w&queries[k])
            if m:hits.append([kind,k,h,','.join(m)]);q[3]+=1
    for k,v in counts.items():results.append([kind,len(aa),k,*v])
name='Ribo-seq_ORFs.comprehensive.bed'
bed=retrieve(name,prefix+'phase2/'+name)
loc=[r.split() for r in bed.splitlines() if r.startswith(('chrX\t','chrY\t'))]
assert len(loc)>0
print('X/Y rows',len(loc),'intervals',sum(int(r[1])<2584260 and int(r[2])>2584025 for r in loc))
save('summary','set entries frame exact full_IL end8_IL any8_IL',results)
save('matches','set frame id shared8_IL',hits)
save('sources','name url sha256',sources)
