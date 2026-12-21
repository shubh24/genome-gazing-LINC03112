"""Post hoc check. Compare the entire trimmed insert with three rat Nnat RNAs."""
import gzip, hashlib, json, sys
from pathlib import Path
from analyze import CODE, align, read, reference, save

def transcripts(work):
    dna=json.load(open(work/'nnat.json'))['dna'].upper()
    assert hashlib.sha256(dna.encode()).hexdigest()=='3c3c07fc40a78ae569994d7d1dafdee79a6b3a13ea69b6b3064f7e9d9743b298'
    assert hashlib.sha256((work/'rat.tsv.gz').read_bytes()).hexdigest()=='d2a97b3c900fcb55483b8bcc8f4befd120d3fda6fef39de69a9078852673307c'
    genes={}
    for line in gzip.open(work/'rat.tsv.gz','rt'):
        row=line.split()
        if row[12]!='Nnat' or not row[1].startswith('NM_'):continue
        assert row[2:4]==['chr3','+'] and row[4:6]==['146226406','146228868']
        exons=zip(*[map(int,s.strip(',').split(',')) for s in row[9:11]])
        genes[row[1]]=''.join(dna[a-146226406:b-146226406] for a,b in exons)
    assert sorted(genes)==['NM_001270867.1','NM_053601.2','NM_181687.2']
    return genes

def compare(work):
    ref=reference(work)
    genes=transcripts(work)
    lookup={n:align(s,ref) for n,s,q in map(str.split,open(work/'candidate.txt'))}
    info=[]
    tested=[]
    scores={}
    for r in read('calls.csv'):
        site=int(r['codon'])
        insert,placements=lookup[r['record']]
        p=int(r['insert_start_zero_based'])
        mismatches=dict(placements)[p]
        if insert not in scores:
            scores[insert]=min(sum(a!=b for a,b in zip(insert,rna[j:j+len(insert)]))
                               for rna in genes.values() for j in range(len(rna)-len(insert)+1))
        d=scores[insert]
        offset=3*(site-1)-p
        flank=min(offset,len(insert)-offset-3)
        outside=sum(not 3*(site-1)<=j<3*site for j in mismatches)
        is_rat=r['amino_acid']==CODE[ref[60+3*(site-1):60+3*site]]
        if not is_rat or d<=len(mismatches):
            info.append([site,r['record'],r['triplet'],len(insert),flank,len(mismatches),outside,d,
                         int(d<=len(mismatches)),int(flank>=3)])
        tested.append((site,r['read_group'],r['record'],is_rat,len(mismatches)<d,flank>=3,outside==0))
    save('conflicts','codon record triplet insert_bases closest_edge A_mismatches outside_tested_triplet '
         'best_Nnat_mismatches Nnat_as_good_or_better three_flank_each_side',info)
    out=[]
    for site in range(1,44):
        for mode in ('candidate','beats_Nnat','also_flanks','also_exact_elsewhere'):
            hits=[(group,rec,rat) for c,group,rec,rat,win,flank,clean in tested
                  if c==site and (mode=='candidate' or (win and (mode=='beats_Nnat' or
                    (flank and (mode=='also_flanks' or clean)))))]
            types=set((group,rat) for group,rec,rat in hits)
            out.append([site,mode,len(hits),sum(rat for _,_,rat in hits),len(types),sum(rat for _,rat in types)])
    save('sensitivity','codon condition raw rat_raw distinct rat_distinct',out)

if __name__=='__main__':compare(Path(sys.argv[1]))
