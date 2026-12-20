"""Small variants only. Run in this directory. No individual records."""
import csv, gzip, hashlib, itertools, json, subprocess, sys, tempfile
from pathlib import Path
sys.path.insert(0,'../../rna-pairs')
from fields import sub,rc,target
tmp=tempfile.TemporaryDirectory()
base=Path(sys.argv[1] if len(sys.argv)>1 else tmp.name)
manifest=[]
def get(name,url,start=0,end=0):
    f=base/('linc-'+name)
    args=['-r',f'{start}-{end}','--max-filesize',str(end-start+1)] if end else []
    if not f.exists():
        subprocess.run(['curl','-fsSL','--retry','2',*args,url,'-o',str(f)],check=True)
    if end:assert f.stat().st_size==end-start+1
    manifest.append([url,start,end,hashlib.sha256(f.read_bytes()).hexdigest()])
    return f
def save(name,keys,rows):
    with open(name+'.csv','w',newline='') as out:
        w=csv.writer(out,lineterminator='\n');w.writerow(keys.split());w.writerows(rows)
code=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def translate(seq):
    return ''.join(code[seq[i:i+3]] for i in range(0,len(seq)-2,3))
ref=rc(target)
assert ref[:3]=='ATG' and translate(ref).index('*')==42
variants={}
for kind,name,left,right in [('genomes','x.bin',725505655,728995359),('exomes','ex.bin',129337936,132344541)]:
    url=f'https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/{kind}/gnomad.{kind}.v4.1.sites.chrX.vcf.bgz'
    f=gzip.open(get(name,url,left,right),'rt')
    next(f) # initial partial record
    before=False
    for line in f:
        chrom,p,rs,r,a,q,status,fields=line.strip().split('\t')[:8]
        p=int(p)
        assert chrom=='chrX'
        if p>2584154:break
        if p+len(r)-1<2584026:
            before=True;continue
        info=dict(k.split('=',1) for k in fields.split(';') if '=' in k)
        variants.setdefault((p,r,a),{'id':rs})[kind]=[status,info['AC'],info['AN'],info['nhomalt']]
    assert before and p>2584154
ucsc='https://api.genome.ucsc.edu/getData/track?genome=hg38;track={};chrom=chrX;start=2584025;end=2584154'
for x in json.loads(get('db.json',ucsc.format('dbSnp155')).read_text())['dbSnp155']:
    for a in x['alts'].rstrip(',').split(','):
        variants.setdefault((x['chromStart']+1,x['ref'],a),{'id':x['name']})['db']=1
ens='https://rest.ensembl.org/'
for x in json.loads(get('ens.json',ens+'overlap/region/human/X:2584026-2584154?feature=variation;content-type=application/json').read_text()):
    assert x['strand']==1
    for a in x['alleles'][1:]:
        variants.setdefault((x['start'],x['alleles'][0],a),{'id':x['id']})['ens']=1
rows=[]
for (p,r,a),v in sorted(variants.items()):
    assert len(a)==len(r)==1 and sub(p,p)==r
    i=2584154-p
    mutant=ref[:i]+rc(a)+ref[i+1:]
    k=i//3
    aa=translate(ref)[k];alt=translate(mutant)[k]
    effect='same' if aa==alt else 'start_change' if k==0 else 'stop_loss' if k==42 else 'early_stop' if alt=='*' else 'substitution'
    b=rc(sub(2584039,2584260))
    assert translate(b).index('*')==73
    m=i+106
    change='outside' if m>=len(b) else translate(b)[m//3]+str(m//3+1)+translate(b[:m]+rc(a)+b[m+1:])[m//3]
    row=[v['id'],p,r,a,k+1,ref[k*3:k*3+3],mutant[k*3:k*3+3],aa,alt,effect,change,*v.get('genomes',['']*4),v.get('db',0),v.get('ens',0)]
    assert 'exomes' not in v
    rows.append(row)
    if effect in ['start_change','early_stop','stop_loss']:print(row)
    if effect=='stop_loss':
        print('length to next predicted stop',translate(mutant+rc(sub(2583844,2584025))+rc(json.loads(Path('../../development/last.json').read_text())['dna'][2:].upper())).find('*'))
save('variants','id position ref alt A_site codon new_codon aa new_aa effect B_change filter AC AN nhomalt dbSNP155 Ensembl',rows)
print('ClinVar',len(json.loads(get('clin.json',ucsc.format('clinvarMain')).read_text())['clinvarMain']))
clinical=[]
for name,rs in [('start','rs2046169514'),('stop','rs1388850902')]+[(rs,rs) for rs in ('rs1313712262','rs2046169077','rs2046169388')]:
    clinical.append([rs,len(json.loads(get(name+'.json',ens+'variation/human/'+rs+'?content-type=application/json;pops=1;phenotypes=1').read_text())['phenotypes'])])
save('phenotypes','id ensembl_phenotype_entries',clinical)
save('sources','url byte_first byte_last sha256',manifest)
