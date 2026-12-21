"""Optional two-worker supplement after the archive transfer has finished."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys
from acquire import cache_file, retrieve, usi_of


def run(p):
    queue = json.loads((p / "run_hits.json").read_text())
    order = [(k,scan) for k,hits in queue.items() for scan,z,m,i,*rest in hits if i==18]
    assert len(order)==299 and len(set(order))==299
    records = json.loads((p / "jobs.json").read_text())
    by_id = {(r["key"],r["scan"]): r for r in records}
    tasks = [usi_of(*k) for k in order]
    eligible = [i for i in reversed(range(len(order))) if by_id[order[i]]["class"]=="actin"]

    def one(i):
        # The main queue advances in file order. Keep a large gap for in-flight requests.
        furthest = max((j for j,key in enumerate(tasks) if j not in assisted and
                        cache_file(p,key).exists()),default=-1)
        if i < furthest + 100 or cache_file(p,tasks[i]).exists():
            return
        retrieve(p,tasks[i])

    assisted=set(eligible[:60])
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(one,eligible[:60]))


if __name__=="__main__":
    run(Path(sys.argv[1]))
