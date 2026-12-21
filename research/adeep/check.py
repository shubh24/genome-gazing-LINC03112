"""Check the saved summaries offline. Run from this folder."""
from collections import Counter
import hashlib
from sites import A, translated,read

assert A==read('../kozak/example.csv')[0]['predicted_A_with_stop'].rstrip('*')
controls=read('controls.csv')
assert len(controls)==6
assert Counter((x['strand'],x['identical'])for x in controls)=={('+','41'):2,('-','41'):2,('+','42'):1,('-','42'):1}
for r in controls:
    ref=next(x for x in read('../pondfish/fish.csv') if x['accession']==r['accession'])
    assert r['prediction']==ref['prediction'] and r['intact']=='1'

hits=read('hits.csv')
assert [(r['chrom'],int(r['identical'])) for r in hits]==[('chrX',42),('chrY',42),('NC_133684.1',34),('NC_133727.1',34),('NC_090433.1',35)]
hist=read('histogram.csv')
summ=read('summary.csv')
assert len(summ)==6
for s in summ:
    bins={int(x['identical']):int(x['windows']) for x in hist
          if x['assembly']==s['assembly'] and x['filter']==s['filter']}
    assert sum(bins.values())==int(s['windows'])
    assert max(bins)==int(s['max_identity']) and bins[max(bins)]==int(s['at_max'])
    assert max(k for k in bins if k<32)==int(s['next_below32'])<=16
    assert sum(n for k,n in bins.items() if k>=32)==int(s['at_least32'])==sum(
        r['assembly']==s['assembly'] and (s['filter']=='continuous' or r['intact']=='1') for r in hits)
sites=read('sites.csv')
assert len(sites)==3
for r in sites:
    hit=next(x for x in hits if x['chrom']==r['accession'])
    dna=r['aligned_DNA']
    aa=translated(dna)
    assert len(dna)==129==int(r['high129'])-int(r['low129'])+1
    assert aa==hit['aligned_peptide']+'*' and dna[-3:]==r['stop']=='TGA'
    assert sum(x==y for x,y in zip(aa,A))==int(r['identical'])
    assert aa[32]+aa[37]+aa[39]==r['aligned_33_38_40']
    assert aa[32:38]=='CRDVDY'
    extra=int(r['length'])==43
    assert r['predicted']==('M' if extra else '')+aa[:-1]
    assert r['start_context'][10:13]=='ATG'
    assert (not extra and dna[:3]=='ATG') or (extra and r['before']=='ATG' and dna[:3]=='CAC')
    assert r['at_minus106_aligned']!='ATG' and r['at_minus106_start']!='ATG'
verified=read('verification.csv')
assert len(verified)==4
for v in verified:
    r=next(x for x in sites if x['accession']==v['accession'])
    dna=('ATG' if int(v['n'])==132 else '')+r['aligned_DNA']
    assert hashlib.sha256(dna.encode()).hexdigest()==v['oriented_DNA_sha256']
markers=read('markers.csv')
assert len(markers)==4 and all(x['gene']=='SLC25A15' for x in markers)
exons=[r for r in read('nearby.csv') if r['type']=='exon']
assert len(exons)==1 and exons[0]['transcript']=='XR_012942191.1'
assert exons[0]['exact_129_transcript_position']=='1334'
assert [int(r['hits']) for r in read('local.csv')]==[0,0,0,288]
assert len(read('sources.csv'))==7
print('Verified E105. Two lamprey regions, one hagfish region, two human copies and six strand controls.')
