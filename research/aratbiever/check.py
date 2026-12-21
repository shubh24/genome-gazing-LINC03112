"""Offline consistency checks for the paused E124 results. No network access."""
from collections import Counter
from screen import check_seq,read,forms

def total(rows,key):
    return sum(int(r[key])for r in rows)

check_seq()
archive,=read('archive')
assert (archive['size'],archive['compressed'],archive['crc32'])==('495874030','108233425','08c51bb8')
sources=read('sources')
assert len(sources)==5 and all(len(r['sha256'])==64 for r in sources)
assert sources[-1]['sha256']=='b678f3e3b29f5140a3634c641a0fea7893ac7ad5a9c0085a600fc92f11cc8add'
runs=read('runs')
assert len(runs)==18 and len(set((r['sdrf_group'],r['technical'])for r in runs))==18
assert [total(runs,s)for s in 'rows reverse contaminant direct no_scan'.split()]==[1031463,1103,8851,658415,363094]
for r in runs:assert int(r['rows'])==sum(int(r[k])for k in ('reverse','contaminant','direct','no_scan'))
assert total(read('charges'),'direct')==658415
for s in ('direct','no_scan'):
    assert sum(int(r['rows'])for r in read('types')if r['status']==s)==total(runs,s)
assigned=read('assigned')
assert [int(r['distinct_sequences'])for r in assigned]==[58504,45965]
assert all(v=='0'for r in assigned for k,v in r.items()if k not in ('status','distinct_sequences'))
assert len(read('controls'))==6 and total(read('controls'),'picked')==5
elig=read('eligibility')
assert [r['length_mass_ok']for r in elig]==['1']*11+['0','0']
for row,model in zip(elig[:11],forms(),strict=True):
    assert abs(float(row['neutral_Da'])-model[-1])<1e-6
    assert row['possible_charge']
hits=read('hits')
assert len(hits)==1250 and all(int(r['form'])<4 and r['exact_seq']=='0' for r in hits)
mass=read('masses')
assert len(mass)==11 and total(mass,'direct_label5')==112 and total(mass,'no_scan_label5')==80
for tolerance,expected in [('4.5',(110,100,22)),('5',(115,102,23))]:
    rows=[r for r in read('isotopes')if r['tolerance_ppm']==tolerance]
    assert len(rows)==11
    assert tuple(total(rows,k) for k in ('direct_no_shift','theory_and_no_shift','no_shift_assignments'))==expected
    for r in rows:
        selected=[h for h in hits if h['form']==r['form'] and h['status']=='direct' and 2<=int(h['charge'])<=5 and abs(float(h['selected_ppm']))<=float(tolerance)]
        for step,key in enumerate(('direct_no_shift','plus_minus_1','plus_minus_2')):
            assert sum(abs(int(h['isotope_shift']))<=step for h in selected)==int(r[key])
        assert r['direct_no_shift']==r['no_shift_scans']
assert total(rows,'plus_minus_2')==1167
alternatives=read('alternatives')
assert len(alternatives)==23 and sum(bool(r['E119_tested'])for r in alternatives)==3
assert [total(alternatives,k)for k in ('no_shift4_5','no_shift5','also_label5','selected')]==[110,115,102,23]
selection=read('selection')
assert len({(r['run'],r['scan']) for r in selection})==len(selection)==35
assert sum(r['role']=='A' for r in selection)==30
assert sum(r['role']=='A' and r['isotope_shift']=='0'for r in selection)==23
available=read('available')
assert [r['index']for r in available]==[str(i)for i in range(35)]
assert Counter(r['result']for r in available)=={'ok':3,'curl_28':15,'500':1,'stopped':3,'not_requested':13}
spec=read('spectra')
assert [r['index']for r in spec]==[r['index']for r in available if r['ok']=='1']==['3','6','10']
for r in spec:
    entry=selection[int(r['index'])]
    assert r['run']==entry['run'] and r['target']==entry['role']
    assert r['agrees']=='1' and len(r['sha256'])==64 and int(r['peaks'])>0
scores=read('scores')
assert len(scores)==15 and {r['index']for r in scores}=={'3','6','10'}
primary=[s for s in scores if s['top']=='50'and s['tolerance_Da']=='0.5']
assert [(s['index'],s['model'],int(s['breaks']),int(s['possible']))for s in primary]==[
 ('3','assigned',9,11),('6','assigned',6,9),('6','A',1,9),('10','assigned',8,10),('10','A',2,9)]
for s in scores:
    assert int(s['pass'])==int(s['model']=='assigned')
    if s['model']=='A'and s in primary:
        assert s['trials']=='499' and s['flag']=='0' and int(s['at_least_score'])>0
for r in read('summary'):
    sub=[s for s in scores if s['model']==r['model'] and s['top']==r['top'] and s['tolerance_Da']==r['tolerance_Da'] and (s['target']=='A')==(r['target']=='A')]
    assert len(sub)==int(r['records']) and total(sub,'pass')==int(r['passed'])
print('E124 verified the table counts and pause record. Two candidate spectra and one control were checked.')
