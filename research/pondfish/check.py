"""Check the saved coordinates and coding counts offline."""
import csv
from scan import compare, RECORDS, translate

with open('fish.csv') as f:
    rows=list(csv.DictReader(f))
assert len(rows)==3
for r,(species,tag,a,b,sign),expected in zip(rows,RECORDS,[
    ('18','17','73.8','42','none','TTA'),
    ('16','12','81.0','41','I5V','GTG'),
    ('18','15','69.0','41','V8I','CCG')],strict=True):
    assert (species,tag,sign)==(r['species'],r['accession'],r['strand'])
    assert int(r['printed_start'])==a and int(r['printed_end'])==b and b-a==126
    assert int(r['start1'])==a-2*(sign=='-') and int(r['end1'])==b+2*(sign=='+')
    assert tuple(r[k] for k in 'DNA_changes third_changes GC3_percent AA_matches AA_changes B_minus106'.split())==expected
    assert list(map(str,compare(r['DNA'])))==list(r.values())[7:16]
    assert len(r['DNA'])==129 and translate(r['DNA']).count('*')==1
    assert r['start']=='ATG' and r['stop']=='TGA' and r['sites33_38_40']=='CCH'
    assert len(r['A17'])==17 and r['A17'][10:]==r['DNA'][:7]
    assert r['A17'][7]==r['minus3']=='G' and r['A17'][13]==r['plus4']=='C'
    assert len(r['window_sha256'])==64
print('Verified three cartilaginous fish sequences, coordinates and predicted amino acid changes.')
