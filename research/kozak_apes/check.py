"""Offline checks for the published start and stop contexts, including prior E002 results."""
import csv
import hashlib
import os
from collections import Counter
from pathlib import Path

os.chdir(Path(__file__).resolve().parent)
from locate import tar

def table(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

def sha(seq):
    return hashlib.sha256(seq.encode()).hexdigest()

def site(row):
    return row['accession'],row['chrom'],row['start1']

panel,primary,alt,status,inputs=map(table,['panel','primary','alternates','status','intervals'])
sites={site(row):row for row in table('sites')}
assert len(panel)==33 and len(status)==34 and len(inputs)==44
assert sum(int(r['end'])-int(r['start0']) for r in inputs)==340400000
assert set(r['accession'] for r in status)=={'hg38'}|set(r['accession'] for r in panel)
assert Counter(r['result'] for r in status)==dict(primary=16,no_match=7,no_named_interval=6,assembly_check=5)
assert len(primary)==len(set(r['species'] for r in primary))==16
assert len(sites)==len(primary)+len(alt)==25
assert sum(int(r['hits']) for r in inputs)==24
assert sum(r['chrom']=='Y' for r in alt)==4
assert Counter(r['group'] for r in primary)==dict(ape=11,old=3,new=2)
for r in primary+alt:
    s=sites[site(r)]
    up,a=s['minus129_to_minus1'],s['A129']
    assert len(up)==len(a)==129 and set(up+a)<=set('ACGT')
    assert int(r['end1'])-int(r['start1'])+1==129 and r['strand'] in '+-'
    assert min(int(r['upstream_kmers']),int(r['downstream_kmers']))>=5
    assert sha(a)==r['A_sha256'] and sum(x!=y for x,y in zip(tar,a))==int(r['A_mismatches'])
    assert a[111:114]==r['codon38'] and a[113:116]==r['triplet113']
    assert a[:3]=='ATG' and r['B_aligned']=='ATG' and r['A_peptide_matches']=='True'
    d=int(r['distance'])
    assert up[-d:-d+3]==r['B_aligned'] and up[-106:-103]==r['fixed_minus106']
    assert r['ATG_before_A']=='|'.join(str(129-i) for i in range(129) if (up+a)[i:i+3]=='ATG')
    for label,offset in [('A',129),('B',129-d)]:
        window=(up+a)[offset-10:offset+7]
        assert window==r[label+'17'] and window[7]==r[label+'_minus3'] and window[13]==r[label+'_plus4']
    stop=next((k for k in range(-d,127,3) if (up+a)[129+k:132+k] in ['TAG','TAA','TGA']),None)
    assert r['first_B_stop_from_A']==('' if stop is None else str(stop))
    assert r['B_aa']==('' if stop is None else str((d+stop)//3))
    if r['chrom']=='Y':
        x=next(v for v in primary if v['species']==r['species'])
        assert all(r[k]==x[k] for k in ['A17','B17','distance','first_B_stop_from_A'])

apes=[r for r in primary if r['group']=='ape']
monkeys=[r for r in primary if r['group']!='ape']
def same(r):
    return r['A17']=='CGCTGGGGCCATGCAGT' and r['B17']=='AGCATTGCGGATGCGGC'
assert sum(map(same,apes))==10 and sum(map(same,monkeys))==3
assert all(r['codon38']=='TGT' and r['triplet113']=='TGA' for r in apes)
assert all(r['codon38']=='TGC' and r['triplet113']=='CGA' and not r['B_aa'] for r in monkeys)
assert Counter((r['distance'],r['B_aa']) for r in apes)=={('106','73'):10,('107','43'):1}
assert all(r['B_minus3']==r['B_plus4']=='C' for r in primary)
assert all(r['A_minus3']=='G' and r['A_plus4']=='C' for r in primary if r['species']!='Hoolock leuconedys')

# E002 repeated human reference in the two alignment sources. Count each species only once.
aliases=dict(hg38='Homo sapiens',chlSab2='Chlorocebus sabaeus',panTro4='Pan troglodytes',
             ponAbe2='Pongo abelii',nomLeu3='Nomascus leucogenys')
overlap=set()
for r in table('../evolution/frames'):
    name=aliases.get(r['assembly'],r['assembly'].replace('_',' ').capitalize())
    point=next((x for x in primary+alt if x['species']==name),None)
    if point:
        assert point['A_sha256']==sha(r['A_DNA']) and point['distance']==r['distance_to_A']
        assert point['first_B_stop_from_A']==r['first_stop_relative_to_A_if_ATG']
        overlap.add(name)
assert len(overlap)==8
print('Verified 16 primary sites and 9 extra sites. All 8 shared species agree with E002.')
