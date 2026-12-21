"""Match each candidate to its 21-base genomic anchor and a possible insert."""
from pathlib import Path
from collections import Counter,defaultdict
import csv,sys
rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
root=Path(sys.argv[1]).resolve()
runs=sorted(r['run_accession'] for r in csv.DictReader((root/'ena.tsv').open(),delimiter='\t') if r['sample_title'].startswith(('Ribo_6h_KCl_DMSO_', 'Ribo_6h_KCl_Harringtonin_')))
assert runs==['SRR191650'+str(i) for i in range(65,71)]
def refs():
    for row in (root/'refs.tsv').read_text().splitlines():
        gene,zero,seq=row.split()
        yield gene,int(zero),seq
def indexes():
    loc={}
    for line in (root/'locations.tsv').open():
        seq,num,xy,outside=line.split()
        loc[seq]=(int(num),int(xy),int(outside))
    good={}
    global_counts=Counter()
    for gene,zero,seq in refs():
        target=gene=='LINC03112'
        for j in range(len(seq)-20):
            k=seq[j:j+21]
            if 'N' in k:continue
            a,b,c=loc[k];d,e,f=loc[rc(k)]
            assert a==d
            usable=(a==1 and ((b+e in [1,2] and c+f==0) if target else (b+e==0 and c+f==1)))
            global_counts['target' if target else 'ctrl',usable]+=1
            if usable:
                good[k]=(gene,j-zero,seq[j:j+40])
    return good,global_counts
def samples():
    for k in runs:
        if (root/(k+'.hits')).exists():yield k
def save(name,cols,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(cols.split())
        w.writerows(rows)
def parse(s,good):
    # Raw read index 3 is the first aligned base after removal of 3 extra bases.
    key=s[3:24];direction='+'
    if key not in good:
        key=rc(key)
        if key not in good:return 'no_anchor',None
        direction='-'
    gene,start,ref=good[key]
    if direction=='-':return 'reverse',None
    end=s.find('A'*8,21)
    if end<0:return 'no_tail',None
    length=end-3
    if not 21<=length<=38:return 'other_length',None
    insert=s[3:end]
    errors=sum(x!=y for x,y in zip(ref,insert))
    if not ref.startswith(insert):return 'partial' if not errors else 'mismatch',None
    return 'exact',(gene,start,length)
