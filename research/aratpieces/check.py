"""Reconcile E119 tables without a network connection."""
from collections import Counter
from survey import ROOT, RAT, HUMAN, forms, read, SPANS, CONTROL

def rows(name,**kwargs):
    return [r for r in read(ROOT/(name+'.csv')) if all(r[k]==str(v) for k,v in kwargs.items())]

def total(table,field):
    return sum(int(x[field]) for x in table)

assert len(RAT)==len(HUMAN)==42
assert [i+1 for i,(a,b) in enumerate(zip(RAT,HUMAN)) if a!=b]==[3,5,12,18,36,42]
ref=next(r for r in read(ROOT.parent/'animalstarts/sequences.csv') if r['assembly']=='rn7')
assert RAT+'*'==ref['prediction']
assert len(rows('sources'))==16 and all(len(r['sha256'])==64 for r in rows('sources'))
assert rows('library')[0]['sequences']=='31562'
tables=rows('tables')
assert len(tables)==3 and total(tables,'direct')==59313 and total(tables,'eligible')==60034
assert total(rows('reported'),'IL_containing')==0 and len(rows('reported'))==20
assert all(r['direct_inside_at_least7']=='0' for r in rows('reported') if r['source']!='rat.fasta')
assert len(rows('controls'))==18 and len(rows('slice_controls'))==12
assert all(r['annotated_direct_distinct']=='0' for r in rows('controls',gene='Tomm7'))
assert [r['annotated_direct_distinct'] for r in rows('controls',gene='Uqcr11')]==['0','1','1']
for file,count,total_scans,usable,hits in [('runs',4,151089,141225,39),('slice_runs',32,1284395,1247306,317)]:
    runs=rows(file)
    assert len(runs)==count and total(runs,'scans')==total_scans
    assert total(runs,'usable')==usable and total(runs,'hits')==hits
    for r in runs:
        assert int(r['usable'])==sum(int(r[k]) for k in ('assigned','decoy','unassigned'))<=int(r['scans'])
forms_list=forms()
assert len(forms_list)==len(rows('masses'))==11
for f,entry in zip(forms_list,rows('masses')):
    assert abs(float(entry['neutral_Da'])-f[-1])<1e-6
    assert entry['piece']==f[0] and entry['sequence']==f[1].upper()
for file,scope in [('masses',rows('selection',role='A')),('slice_forms',rows('slice_masses'))]:
    for r in rows(file):
        matches=[s for s in scope if s['form']==r['form'] and r.get('source')==s.get('source')]
        assert len(matches)==int(r['hits'])
        for k in ['assigned','decoy','unassigned']:
            assert int(r[k])==sum(t['status']==k for t in matches)
    for s in scope:
        i=int(s['form'])
        assert i<4
        assert abs(float(s['ppm']))<=5
        assert abs((float(s['mass_Da'])/forms_list[i][-1]-1)*1e6-float(s['ppm']))<0.0001
assert len(rows('slice_masses',status='unassigned'))==158
assert len(rows('slice_masses',status='assigned'))==159
assert len(rows('selection',role='A',status='unassigned'))==8
assert len(rows('selection',role='A',status='assigned'))==30
assert len(rows('selection',role='A',status='decoy'))==1
assert len({r['sha256'] for r in rows('spectra',strict='1')})==54
assert all(abs(float(r['rt_difference_s']))<.031 for r in rows('spectra'))
assert len(rows('scores'))==186
for s in rows('scores'):
    assert int(s['passes'])==int(int(s['cuts'])>=5 and int(s['cuts'])>=0.60*int(s['possible']) and float(s['intensity'])>=0.15)
    assert s['raw_within10']=='1'
for k in (50,100):
    a={r['index']:r for r in rows('scores',model='A',top=k)}
    others=rows('scores',model='other',top=k)
    assert len(a)==len(others)==39
    assert total(a.values(),'passes')==0 and max(int(r['cuts'])for r in a.values())==3
    assert all(float(r['score'])>float(a[r['index']]['score']) for r in others)
for r in rows('summary'):
    subset=[s for s in rows('scores',top=r['top'],model=r['model']) if r['status'] in (s['status'],'all')]
    assert int(r['spectra'])==len(subset) and int(r['passed'])==total(subset,'passes')
controls=rows('scores',model='control',top=50)
assert Counter(r['role'] for r in controls if r['passes']=='1')=={'Actb':2,'Gapdh':4,'Atp5me':3,'Atp5mf':2}
assert total(rows('alternatives'),'passed')==28 and total(rows('alternatives'),'outscored_A')==39
assert min(float(r['difference_Da']) for r in rows('actin'))>3.99
mapping=rows('mapping')
assert len(mapping)==158 and total(mapping,'scan_is_precursor')==0
assert Counter(int(r['precursor_ids']) for r in mapping)=={1:100,2:32,3:17,4:5,5:3,6:1}
assert len(rows('retry'))==9 and len(rows('probe'))==6
assert len(rows('availability'))==4
for r in rows('probe'):
    if r['match']:
        ok=abs(float(r['expected_mz'])-float(r['found_mz']))<.02 and abs(float(r['expected_sec'])-float(r['found_sec']))<3 and r['expected_z']==r['found_z'] and r['level']=='2'
        assert int(r['match'])==int(ok)
print('E119 verified 3 peptide lists, 36 instrument runs, 317 slice mass matches and 54 neuron spectra.')
