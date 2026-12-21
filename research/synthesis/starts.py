"""Find standard ATG starts through A in selected first-exon models on GRCh38."""
from pathlib import Path
import csv,re,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'rna-pairs'))
from fields import sub,rc,target

models={}
for line in Path('../longreads/locus.gtf').read_text().splitlines():
    chrom,_,feature,a,b,_,strand,_,label=line.split('\t')
    if feature=='exon' and strand=='-' and int(a)==2583844:
        name=re.search('transcript_id "([^"]+)"',label)[1]
        models[name]=(chrom,int(a),int(b))
with open('../replication/organoid.csv') as f:
    for r in csv.DictReader(f):
        models[r['id']]=(r['chrom'],int(r['first_start']),int(r['first_end']))
assert len(models)==3
# All calculations use the saved chromosome X reference. The Y model starts inside
# the X/Y-identical interval verified in the original organoid comparison.
with open('starts.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('model label first_base bases_before_A start_offset_from_A start_base stop_offset_from_A stop_base potential_amino_acids'.split())
    for name,(chrom,lo,hi) in models.items():
        s=rc(sub(lo,hi))
        a=hi-2584154
        assert s[a:a+129]==rc(target)
        for i in range(a+1):
            if s[i:i+3]!='ATG':
                continue
            stop=next(j for j in range(i+3,len(s)-2,3) if s[j:j+3] in {'TAA','TAG','TGA'})
            w.writerow([name,chrom,hi,a,i-a,hi-i,stop-a,hi-stop,(stop-i)//3])
