"""Match the transcript-sense windows, verify flanking DNA, and score each species once."""
from api import jobs, manifest
from fetch import panel,folder
from locate import tar,sub,rc,scan
import hashlib,csv,itertools
from collections import defaultdict
gcode=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def aa(s):
    return ''.join(gcode.get(s[j:j+3],'?') for j in range(0,len(s)-2,3))
def write(name,rows):
    with open(name+'.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
def sha(s):return hashlib.sha256(s.encode()).hexdigest()
def shared(a,b):
    keys=lambda s:{s[i:i+12] for i in range(len(s)-11)}
    return len(keys(a)&keys(b))
def align(a,b):
    # Unit substitution, insertion and deletion costs. Anchor the ends by the A start.
    n,m=len(a),len(b)
    f=[list(range(m+1))]
    for i in range(1,n+1):
        t=[i];f.append(t)
        for j in range(1,m+1):t.append(min(f[i-1][j-1]+(a[i-1]!=b[j-1]),f[i-1][j]+1,t[-1]+1))
    mapping={}
    i,j=n,m
    while i>0 and j>0:
        if f[i][j]==f[i-1][j-1]+(a[i-1]!=b[j-1]):mapping[i-n-1]=j-m-1;i-=1;j-=1
        elif f[i][j]==f[i-1][j]+1:i-=1
        else:j-=1
    return mapping
human=rc(sub(2584026-800,2584154+800))
assert len(human)==1729 and human[800:929]==tar
sites=[]
def record(row,chrom,name,low,strand,r):
    a=r[800:929];a17=r[790:807]
    d=align(human[600:800],r[600:800])
    pos=d.get(-106)
    assert pos and [d.get(i) for i in [-105,-104]]==[pos+1,pos+2]
    b17=r[790+pos:807+pos]
    sites.append(dict(accession=row['accession'],chrom=chrom,start1=low+1,minus129_to_minus1=r[671:800],A129=a))
    assert set(r[671:929]) <= set('ACGT')
    atgs='|'.join(str(800-i) for i in range(800-129,800) if r[i:i+3]=='ATG')
    bcds=aa(r[800+pos:929])
    bs=bcds.find('*')
    pre=shared(human[300:665],r[300:665])
    post=shared(human[929:1250],r[929:1250])
    return dict(**row,chrom=chrom,sequence=name,start1=low+1,end1=low+129,strand=strand,
        A17=a17,A_minus3=a17[7],A_plus4=a17[13],B17=b17,B_minus3=b17[7],B_plus4=b17[13],
        distance=-pos,B_aligned=b17[10:13],fixed_minus106=r[694:697],codon38=a[111:114],
        triplet113=a[113:116],first_B_stop_from_A=pos+3*bs if bs>=0 and bcds[0]=='M' else '',
        B_aa=bs if bs>=0 and bcds[0]=='M' else '',ATG_before_A=atgs,
        A_mismatches=sum(x!=y for x,y in zip(a,tar)),A_peptide_matches=aa(a)==aa(tar),
        upstream_kmers=pre,downstream_kmers=post,A_sha256=sha(a),local_sha256=sha(r))
catalog={r['accession']:r for r in panel}
matches=[];inputs=[];status=[]
matches.append(record(dict(group='ape',species='Homo sapiens',accession='hg38',build='GRCh38'),'X','NC_000023.11',2584025,'-',human))
for (acc,chrom,seqname,lo,hi),digest in manifest():
    f=folder/f'{acc}.{chrom}.{lo}.dna'
    s=f.read_text()
    assert len(s)==hi-lo and sha(s)==digest
    n=0
    for strand,i,seq,err in scan(s):
        matches.append(record(catalog[acc],chrom,seqname,i+lo,strand,seq));n+=1
    inputs.append(dict(accession=acc,chrom=chrom,sequence=seqname,start0=lo,end=hi,sha256=sha(s),hits=n))
primary=[];alternate=[]
for row in [matches[0]]+panel:
    acc=row['accession']
    available=[x for x in matches if x['accession']==acc]
    nonY=[x for x in available if x['chrom']!='Y']
    if not nonY:result='no_match' if any(x['accession']==acc for x in inputs) else 'no_named_interval'
    elif len(nonY)>1:result='ambiguous'
    elif min(nonY[0]['upstream_kmers'],nonY[0]['downstream_kmers'])<5:result='weak_flank'
    else:
        result='assembly_check' if row['group']=='check' else 'primary'
        if result=='primary':primary.append(nonY[0])
    status.append(dict(species=row['species'],accession=acc,result=result,y_hits=len(available)-len(nonY)))
    alternate.extend(x for x in available if x not in primary)
for k,rows in [('sites',sites),('primary',primary),('alternates',alternate),('intervals',inputs),('status',status)]:write(k,rows)
