"""Repeat the E002 comparisons with actual flanking letters in the aligned species."""
import csv
import json
import sys
from pathlib import Path
from scores import features, table, figure4, write, controls

home=Path(__file__).resolve().parents[2]
evol=home/'research'/'evolution'
ape={'hg38','panTro4','ponAbe2','nomLeu3'}
monkey={'chlSab2','cercocebus_atys','cebus_imitator','aotus_nancymaae','macaca_nemestrina'}
rc=lambda s:s.upper().translate(str.maketrans('ACGT','TGCA'))[::-1]


def ucsc_alignments(wanted):
    # Reverse the contiguous blocks relative to human + strand.
    blocks=[]
    last=2584025
    for chunk in (evol/'region.maf').read_text().split('a score=')[1:]:
        seqs=[line.split() for line in chunk.splitlines() if line.startswith('s ')]
        b={s[1].split('.')[0]:s for s in seqs}
        assert len(seqs)==len(b)
        x=b['hg38']
        assert x[1]=='hg38.chrX' and x[4]=='+' and int(x[2])==last
        last+=int(x[3])
        blocks.append(b)
        if last>=2584025+246:break
    def joined(name):
        parts=[b[name] for b in blocks if name in b]
        assert all(a[1]==b[1] and a[4]==b[4] and int(a[2])+int(a[3])==int(b[2])
                   for a,b in zip(parts,parts[1:]))
        return rc(''.join(b[name][-1] if name in b else '-'*len(b['hg38'][-1]) for b in blocks))
    for k in sorted(wanted):
        yield k,joined('hg38'),joined(k)


def ensembl_alignments(wanted):
    arr=json.loads((home/'extended.json').read_text())[0]['alignments']
    human=next(x for x in arr if x['species']=='homo_sapiens' and x['seq_region']=='X')
    assert human['strand']==-1
    for row in arr:
        if row['species'] in wanted and row['seq_region']!='Y':
            yield row['species'],human['seq'].upper(),row['seq'].upper()


def contexts():
    locus=json.loads((home/'rna-pairs'/'locus.json').read_text())
    assert locus['genome']=='hg38' and locus['chrom']=='chrX'
    # The RNA model is on the reverse strand and has a continuous first exon here.
    assert any('\texon\t2583844\t2584611\t.\t-\t' in l and 'PB.107472.768' in l
               for l in (home/'research/longreads/locus.gtf').read_text().splitlines())
    exon=rc(locus['dna'][2583843-locus['start']:2584611-locus['start']])
    a=2584611-2584154
    ref=exon[a:a+129]
    assert ref==rc(json.loads((home/'human.json').read_text())['dna'])
    previous={(r['dataset'],r['assembly']):r for r in csv.DictReader((evol/'frames.csv').open())}
    output=[]
    seen=set()
    for source,method in [('UCSC',ucsc_alignments),('Ensembl',ensembl_alignments)]:
        for name,h,s in method({k for d,k in previous if d==source}):
            row=previous[source,name]
            assert (source,name) not in seen
            seen.add((source,name))
            raw_h=h.replace('-','')
            assert raw_h.count(ref)==1
            anchor=raw_h.index(ref)
            hh=[j for j,x in enumerate(h) if x!='-']
            seq=s.replace('-','')
            ia,ib=[len(s[:hh[i]].replace('-','')) for i in (anchor,anchor-106)]
            assert seq[ia:ia+129]==row['A_DNA']
            assert seq[ib:ib+3]==row['aligned_start']=='ATG' and ia-ib==int(row['distance_to_A'])
            items=[seq[i-6:i+5] for i in [ia,ib]]
            assert all(len(x)==11 and x[6:9]=='ATG' and set(x)<=set('ACGT') for x in items)
            if name in ('hg38','homo_sapiens'):
                assert items==[exon[i-6:i+5] for i in [a,a-106]]
            if name=='homo_sapiens':continue
            group='ape' if name in ape else 'monkey' if name in monkey else 'other'
            output.append([source,name,group,ia-ib,row['first_stop_relative_to_A_if_ATG'],*items])
    assert seen==set(previous) and len(output)==13
    return output


if __name__=='__main__':
    model=table(sys.argv[1])
    direct=figure4(sys.argv[1])
    controls(model,direct)
    cases=contexts()
    rows=[]
    for dataset,k,group,spacing,stop,x,y in cases:
        rows.append([dataset,k,group,spacing,stop,x,y,features(x),features(y),model[x][0],model[y][0]])
    write('pairs','source assembly group separation stop_first_relative_to_A A B_aligned A_features B_features A_model B_model',rows)
    detail=[]
    for s in sorted({item for row in cases for item in row[-2:]}):
        observed=round(direct[s]['B']*100) if s in direct else ''
        detail.append([s,s[3],s[9],features(s),int('ATG' in s[:6]),*model[s],observed])
    write('contexts','context minus3 plus4 features earlier_ATG model lower95 upper95 percentile fig4_observed',detail)
