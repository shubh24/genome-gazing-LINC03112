"""Apply the Kdm2b splice search to Rnf2 samples."""
from pathlib import Path
import sys,csv
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D/'../mouse_kdm2b'))
from local_joins import scan
with (D/'manifest.csv').open() as f:
    rows=list(csv.DictReader(f))
assert len(rows)==4
with (D/'local_joins.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('run tissue group donor_last acceptor_first previous crosses_target pairs distinct A30_same_pair'.split())
    for r in rows:
        sample=dict(run=r['run'],tissue='Hippocampus',group=r['label'].split('_')[3])
        w.writerows(scan(sample,Path(sys.argv[1])))
