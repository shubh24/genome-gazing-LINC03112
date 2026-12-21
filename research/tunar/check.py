"""Check saved results with no network access."""
import csv
from pathlib import Path
def rows(name):
    return list(csv.DictReader((Path(__file__).parent/(name+'.csv')).open()))
data=rows('observed')
control=[r for r in data if r['reference']=='control']
tunar=[r for r in data if r['reference']=='TUNAR']
assert len(data)==116 and len({r['scan'] for r in data})==116
assert len(control)==109 and len({r['peptide'] for r in control})==77
assert sum(int(r['pass_both']) for r in control)==90
assert len(tunar)==7 and all(float(r['psm_q'])>.36 and int(r['cuts'])<=4 and r['pass_both']=='0' for r in tunar)
model=rows('model')
assert len(model)==7 and len({r['peptide'] for r in model})==6 and all(r['pass_both']=='1' for r in model)
coverage=rows('coverage')
assert len(coverage)==24 and all(r['distinct_matches']=='0' for r in coverage if r['target'] in ['TUNAR','LINC03112_A'])
assert next(r for r in coverage if r['target']=='PLN' and r['source'].startswith('PeptideAtlas'))['distinct_matches']=='9'
print('TUNAR checks passed')
