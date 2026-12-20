from pathlib import Path
import sys,concurrent.futures
sys.path.insert(0,'../neural')
from parallel import get
if __name__=='__main__':
    Path('coverage').mkdir(exist_ok=True)
    studies={'SRP132194':[6671885,6671887,6671888,6671889],'SRP119523':range(6144781,6144806),'SRP068192':range(3090630,3090642),'SRP095403':range(5121764,5121776)}
    with concurrent.futures.ProcessPoolExecutor(5) as pool:
        jobs=[pool.submit(get,dict(study=s,run='SRR'+str(i))) for s,runs in studies.items() for i in runs]
        for j in jobs:
            if j.exception():print('Unavailable',j.exception())
