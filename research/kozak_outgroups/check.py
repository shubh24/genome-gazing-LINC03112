"""Check the saved results without network access or local downloads."""
import csv
import os
import re
from pathlib import Path

os.chdir(Path(__file__).resolve().parent)

def read(path, key='source'):
    with open(path) as handle:
        return {r[key]: r for r in csv.DictReader(handle)}

def markers(s):
    assert len(s) == 17 and set(s) <= set('ACGT')
    return s[7] + s[13]

lookups = read('lookups.csv', 'species')
windows = read('windows.csv')
sites = read('sites.csv')
assert len(lookups) == 14
assert {k for k,r in lookups.items() if r['status']=='ok'} == {
    k for k,r in windows.items() if r['resource']=='Ensembl'}
assert len(windows) == 22 and len(sites) == 14
assert {k for k,r in windows.items() if r['hits']=='1'} == set(sites)
assert {k for k,r in windows.items() if r['hits']=='0'} == {
    'loxAfr3','dasNov3','capra_hircus','mustela_putorius_furo','ailuropoda_melanoleuca'}
assert {k for k,r in windows.items() if r['hits']=='no_sequence'} == {
    'orcOrc1','odoRosDiv1','chrAsi1'}
for k, w in windows.items():
    if w['resource']=='Ensembl':
        assert w['assembly']==lookups[k]['assembly'] and lookups[k]['accession']
    if w['hits']!='no_sequence':
        assert re.fullmatch('[a-f0-9]{64}', w['dna_sha256'])
human = sites['hg38']
assert human['A_17']=='CGCTGGGGCCATGCAGT' and human['at_minus106_17']=='AGCATTGCGGATGCGGC'
assert human['B_first_stop']=='113' and human['B_scan']=='stop'
assert (human['A38'], human['overlap113'])==('TGT','TGA')
for k,r in sites.items():
    w = windows[k]
    assert r['assembly']==w['assembly'] and r['chromosome']==w['chromosome']
    assert r['strand']==r['expected']==w['strand']
    assert int(w['start0']) < int(r['A_base1']) <= int(w['end'])
    assert re.fullmatch('[a-f0-9]{64}', r['sha256'])
    assert len(r['A_peptide'])==42 and r['A_stop']=='TGA'
    assert r['A_peptide'][37]=='C' and r['A_peptide'].startswith('M')
    assert not set('*?').intersection(r['A_peptide'])
    assert sum(a==b for a,b in zip(r['A_peptide'], human['A_peptide']))==int(r['A_matches'])>=32
    assert r['A_17'][10:13]=='ATG' and markers(r['A_17'])==r['A_key']=='GC'
    b = r['at_minus106_17']
    pair = markers(b)
    assert b[10:13]==r['triplet']
    assert r['B_key']==(pair if r['triplet']=='ATG' else '')
    if k!='hg38':
        assert (r['A38'],r['overlap113'])==('TGC','CGA')
        assert r['B_first_stop']==''
        assert r['B_scan']==('none_through_A' if r['triplet']=='ATG' else 'no_ATG')
assert {k for k,r in sites.items() if r['B_key']} == {
    'hg38','canFam3','canis_lupus_familiaris','felis_catus'}
assert sites['canFam3']['B_key']=='TT'
assert sites['canis_lupus_familiaris']['at_minus106_17']==sites['felis_catus']['at_minus106_17']=='AGCACTGCGGATGCGGC'
assert len(set(sites)-{'hg38','canFam3'})==12
prior = read('../animalstarts/sequences.csv','assembly')
with open('../animalstarts/intervals.csv') as handle:
    intervals = {r['assembly']: r for r in csv.DictReader(handle) if r['hits']=='1'}
for k in ['rn7','mouse','hg38']:
    r = sites[k]
    old = prior[r['assembly']]
    assert r['A_base1']==old['first' if old['strand']=='+' else 'last']
    assert r['strand']==old['strand'] and r['A_peptide']+'*'==old['prediction']
    assert r['triplet']==old['triplet_minus106'] and r['overlap113']==old['triplet_plus113']
    if k!='hg38':
        assert windows[k]['dna_sha256']==intervals[r['assembly']]['dna_sha256']
print('Kozak outgroups OK. 12 nonprimate species, one extra dog assembly, one human control.')
