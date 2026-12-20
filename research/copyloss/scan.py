"""Summarize public site-level calls. Use a fresh temporary folder or a specified cache."""
from pathlib import Path
import csv, gzip, hashlib, json, re, subprocess, sys, tempfile
import xml.etree.ElementTree as ET
tmp=tempfile.TemporaryDirectory()
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(tmp.name)
sources=[]
def get(key,url,start=None,end=None):
    path=base/('linc-'+key)
    if not path.exists():
        args=[] if start is None else ['-r',f'{start}-{end}','--max-filesize',str(end-start+1)]
        subprocess.run(['curl','-fsSL','--retry','2',*args,url,'-o',str(path)],check=True)
    if start is not None:assert path.stat().st_size==end-start+1
    sources.append([url,start,end,hashlib.file_digest(path.open('rb'),'sha256').hexdigest()])
    return path
def save(name,header,data):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header.split());w.writerows(data)
url='https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/genome_sv/gnomad.v4.1.sv.'
def records(file,chrom,bound):
    # Each byte interval starts on a BGZF boundary. Stop before the partial last block.
    with gzip.open(file,'rt') as f:
        prev=0
        for line in f:
            a=line.rstrip().split('\t')
            if a[0]!=chrom:continue
            p=int(a[1])
            assert prev<=p
            prev=p
            if p>bound:return
            info=dict(k.split('=',1) for k in a[7].split(';') if '=' in k)
            yield p,int(info.get('END',p)),a[2],a[6],info
    raise RuntimeError('Data stop too soon')
fields='SVTYPE EVIDENCE N_BI_GENOS N_HET N_HOMALT AC_XY AC_XX N_BI_GENOS_XY N_BI_GENOS_XX'.split()
target=[]
near=[]
for c,first,last,key in [('X',1664612708,1685612707,'svXfull.gz'),('Y',1732969021,1735969020,'svY.gz')]:
    file=get(key,url+'sites.vcf.gz',first,last)
    recs=list(records(file,'chr'+c,3000000))
    assert recs[0][0]==(10000 if c=='X' else 2781387)
    for p,q,name,status,v in recs:
        if status!='PASS':continue
        row=[name,p,q]+[v.get(k,'') for k in fields]
        if p<=2584154 and q>=2584026:target.append(row)
        if c=='X' and 10001<=p<q<=2781479 and v['SVTYPE']=='DEL' and int(v.get('AC',0))>=10:
            near.append(row)
header='name pos end '+' '.join(fields)
save('overlap',header,target)
save('regional',header,near)
dels={r[0]:r for r in target if r[3]=='DEL' and int(r[7])}
assert len(dels)==2
nn=get('nn.gz',url+'non_neuro_controls.sites.vcf.gz',3294835133,3295535132)
groups=[]
for p,q,name,status,v in records(nn,'chrX',2621440):
    if name not in dels:continue
    assert [name,p,q]+[v.get(k,'') for k in fields]==dels[name]
    for suffix in ['','_non_neuro','_controls_and_biobanks']:
        groups.append([name,suffix[1:] or 'all',*[v[k+suffix] for k in ['N_BI_GENOS','N_HET','N_HOMALT']]])
assert len(groups)==6
save('groups','name subset called heterozygous homozygous',groups)
cnv=get('clinvarCnv.json','https://api.genome.ucsc.edu/getData/track?genome=hg38;track=clinvarCnv;chrom=chrX;start=2584025;end=2584154')
ids=[r['name'] for r in json.load(cnv.open())['clinvarCnv'] if r['origName'].endswith('x0')]
assert len(ids)==7
order='150040,146330,59167,148818,147731,146003,155630'
assert set(ids)=={'VCV'+i.zfill(9) for i in order.split(',')}
vcv=get('vcv.xml','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&id='+order+'&rettype=vcv&is_variationid=true&retmode=xml')
table=[]
for r in ET.parse(vcv).getroot():
    assert r.get('Accession') in ids
    left,right=map(int,re.search(r'chrX:(\d+)-(\d+)',r.get('VariationName')).groups())
    assert left<=2584026<2584154<=2781479<right
    assert r.findtext('.//Attribute[@Type="AbsoluteCopyNumber"]')=='0'
    findings={x.text for x in r.findall('.//Trait[@Type="Finding"]//ElementValue')}
    table.append([r.get('Accession'),left,right,len(r.findall('.//GeneList/Gene')),0,len(findings)])
assert len(table)==7
save('clinical','accession start1 end1 genes reported_copy_number finding_labels',table)
save('sources','url first last sha256',sources)
print('Overlaps',len(target),'PAR1 comparison',len(near),'clinical',len(table))
# Exploratory comparison chosen after observing the two calls.
matched=[r for r in near if 20<=int(r[8])+int(r[9])<=40]
def skew(rows):
    return sum(int(r[8])>=19*int(r[9]) for r in rows)
for label,group in [('all',matched),('depth alone',[r for r in matched if r[4]=='RD'])]:
    print(label,len(group),skew(group))
