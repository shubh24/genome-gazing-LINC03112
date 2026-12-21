"""Verify saved results, earlier masses, scan assignments and complement identities."""
import csv
from collections import Counter
from formula import ROOT, SEQ, PROTON, MASS, MSO, mass, atoms, tables

def read(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f))

for name,(header,rows) in tables().items():
    with (ROOT/(name+'.csv')).open() as f:
        assert list(csv.reader(f)) == [header.split()]+[list(map(str,r)) for r in rows]

v = {r['variant']:r for r in read('precursors.csv')}
assert len(v)==10
assert v['A_AcOx']['formula']==v['actin']['formula']=='C50H88N12O17S'
assert v['other']['formula']=='C53H84N12O17'
assert v['other']['difference_ppm']=='-2.904766'
assert abs(float(v['other']['difference_Da'])-(3*MASS[0]-4*MASS[1]-MASS[4]))<1e-9
assert {s for s,r in v.items() if int(r['within_5ppm'])}=={'A_AcOx','actin','other'}
assert abs(mass(MSO)-63.998286)<1e-6
assert atoms(SEQ['actin'])==atoms(SEQ['A'],True,True)
for source in ('afractions','aneuralfractions'):
    forms = [r for r in read(f'../{source}/forms.csv') if r['target']=='A_start']
    assert len(forms)==4
    for r in forms:
        target,=[x for x in v.values() if all(x[key]==r[key] for key in ('sequence','acetylated'))
                 and x['Met_oxidized']==r['oxidized']]
        assert abs(float(target['neutral_Da'])-float(r['neutral_Da']))<1e-6
old = read('../afractions/actin.csv')
assert len(old)==2 and len(old[1]['accessions'].split())==6
assert all(abs(float(r['neutral_Da'])-float(v['actin']['neutral_Da']))<1e-6 for r in old)

frags = read('fragments.csv')
assert len(frags)==130
for z in (1,2):
    a = [r for r in frags if r['variant']=='A_AcOx' and int(r['charge'])==z and r['loss']=='none']
    assert len(a)==18
    assert {r['ion'] for r in a if r['other_no_loss_20ppm']}=={'b9','y1'}
    assert {r['ion'] for r in a if r['overlapping_windows_with_losses']}=={'b6','b9','y1'}
    assert {r['cut'] for r in a if not r['overlapping_windows_with_losses']}==set('12345678')
    for variant in ('A_AcOx','actin','other'):
        simple = [r for r in frags if r['variant']==variant and int(r['charge'])==z and r['loss']=='none']
        for i in range(1,len(v[variant]['sequence'])):
            pair = [z*(float(r['mz'])-PROTON) for r in simple if int(r['cut'])==i]
            assert len(pair)==2 and abs(sum(pair)-float(v[variant]['neutral_Da']))<3e-7
    loss = [r for r in frags if r['loss']=='CH3SOH' and int(r['charge'])==z]
    assert len(loss)==9 and all(not r['overlapping_windows_with_losses'] for r in loss)
    for r in loss:
        intact,=[x for x in a if x['ion']==r['ion']]
        assert abs((float(intact['mz'])-float(r['mz']))*z-mass(MSO))<3e-7

prior=read('previous.csv')
assert [(r['actin'],r['ELLAVPDNYK'],r['all_scans']) for r in prior]==[('183','54','299'),('234','64','440')]
scans = [r for r in read('../afractions/proxi_scores.csv') if r['form']=='18' and r['top']=='50'
         and r['peptide'] in (SEQ['actin'],SEQ['other'])]
assert len({r['index'] for r in scans})==8
assert Counter(r['ions'] for r in scans)=={'y1+1':5,'':3}
print('E110 verified 10 peptide forms, 130 fragment predictions and two previous scan summaries.')
