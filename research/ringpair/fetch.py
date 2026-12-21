"""Run from research/ringpair with a fresh directory outside Git."""
from pathlib import Path
import sys,os,concurrent.futures
sys.path.insert(0,str(Path('../neural').resolve()))
from parallel import get

studies={'SRP132194':[6671885,6671887,6671888,6671889,6671897,6671905],'SRP159677':range(7789812,7789816)}
if __name__=='__main__':
    os.chdir(sys.argv[1])
    Path('coverage').mkdir(exist_ok=True)
    with concurrent.futures.ProcessPoolExecutor(5) as pool:
        list(pool.map(get,[{'study':s,'run':'SRR'+str(i)} for s,runs in studies.items() for i in runs]))
