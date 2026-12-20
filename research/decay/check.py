"""Run with atlas table folder and GENCODE v47 GTF.gz as arguments."""
from pathlib import Path
import csv, duckdb, gzip, re, sys, statistics, hashlib
from collections import defaultdict, Counter
def save(name,header,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)
# Length of the first exon in transcript order. Offsets count from zero.
exons=[l.split('\t') for l in Path('../longreads/locus.gtf').read_text().splitlines()
       if 'PB.107472.768"' in l and l.split('\t')[2]=='exon']
assert len(exons)==2 and all(e[6]=='-' for e in exons)
junction=max(int(e[4]) for e in exons)-max(int(e[3]) for e in exons)+1
model=next(r for r in csv.DictReader(open('../longreads/sequence_matches.csv')) if r['id']=='PB.107472.768')
save('position','frame translated_residues start_zero_based end_exclusive first_exon_length gap_to_join',
     [(k,n,i,i+3*(n+1),junction,junction-i-3*(n+1)) for k,n in [('A',42),('B',73)] for i in [int(model[k+'_offset'])]])
c=duckdb.read_parquet(str(Path(sys.argv[1])/'final_classification.parquet'))
d=duckdb.read_parquet(str(Path(sys.argv[1])/'final_expression.parquet'))
stages=['iPSC','NPC','CN']
samples=d.columns[1:]
combine=lambda s: '+'.join(x for x in samples if x.startswith(s+'_'))
expr=','.join(combine(s) for s in stages)
data=duckdb.sql('select associated_gene,associated_transcript,structural_category, '+expr+' from d left join c using(isoform)').fetchall()
assert len(data)==d.count('*').fetchall()[0][0]
genes='UPF1 UPF2 SMG1 SMG6 SMG7 CASC3 DHRSX LINC03112'.split()
totals=[sum(x[i] for x in data) for i in range(3,6)]
counts={g:[sum(x[i] for x in data if x[0]==g) for i in range(3,6)] for g in genes}
save('factors','gene iPSC_per_million NPC_per_million CN_per_million',
     [[g]+[round(n*1e6/t,3) for n,t in zip(v,totals)] for g,v in counts.items()])
types={}
with gzip.open(sys.argv[2],'rt') as f:
    for line in f:
        if '\ttranscript\t' not in line:continue
        if line.split('\t')[2]!='transcript':continue
        attrs=dict(re.findall(r'(transcript_id|transcript_type) "([^"]+)"',line))
        types[attrs['transcript_id']]=attrs['transcript_type']
print('GTF sha256',hashlib.file_digest(open(sys.argv[2],'rb'),'sha256').hexdigest())
pairs=defaultdict(lambda:[[0]*3,[0]*3])
used=Counter()
for g,t,cat,*ns in data:
    if cat!='full-splice_match' or types.get(t) not in ('protein_coding','nonsense_mediated_decay'):continue
    idx=int(types[t]=='nonsense_mediated_decay')
    used[types[t]]+=1
    for j,n in enumerate(ns):pairs[g][idx][j]+=n
print(used)
rows=[]
for g,(pc,nmd) in sorted(pairs.items()):
    if min(sum(pc),sum(nmd))<=0:continue
    total=[a+b for a,b in zip(pc,nmd)]
    if min(total)<5:continue
    rows.append([g,*total,*nmd,*[n/t for n,t in zip(nmd,total)]])
save('pairs','gene total0 total4 total30 decay0 decay4 decay30 share0 share4 share30',rows)
summary=[]
for threshold in [5,20,50,100]:
    subset=[r for r in rows if min(r[1:4])>=threshold]
    summary.append([threshold,len(subset),sum(r[-1]>r[-3] for r in subset),sum(r[-1]==r[-3] for r in subset),
                    *[round(statistics.median(r[i] for r in subset),5) for i in [-3,-2,-1]],
                    round(statistics.median(r[-1]-r[-3] for r in subset),5)])
save('summary','minimum genes up ties median0 median4 median30 median_change',summary)
