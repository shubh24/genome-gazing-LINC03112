"""Reproduce the E111 subset. Run inside a fresh checkout with an empty scratch folder."""
import csv
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from acquire import make_jobs, publish, retrieve, usi_of

class Defer:
    # Construct the complete scan list before making requests.
    def submit(self, *_):
        return None

if __name__=='__main__':
    p=Path(sys.argv[1])
    with (Path(__file__).parent/'spectra.csv').open() as stream:
        keep={int(r['index']) for r in csv.DictReader(stream)}
    assert len(keep)==82
    (p/'cache').mkdir(exist_ok=True)
    (p/'proxi').mkdir(exist_ok=True)
    assert all(int(x.stem) in keep for x in (p/'proxi').glob('*.json'))
    jobs,_=make_jobs(p,Defer())
    chosen=[job for job in jobs if job['index'] in keep]
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures=[pool.submit(retrieve,p,usi_of(r['key'],r['scan'])) for r in chosen]
        ok=all(job.result() for job in futures)
        if not ok:
            raise RuntimeError('Not all 82 spectra were available')
    publish(p,chosen)
    assert len(list((p/'proxi').glob('*.json')))==82
