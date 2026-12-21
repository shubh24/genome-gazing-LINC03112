"""Resume the same public jobs. Reuse complete responses and prioritize outliers."""
import json
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
from acquire import cache_file, publish, retrieve, usi_of


def resume(p, limit=8):
    records=json.loads((p/"jobs.json").read_text())
    assert len(records)==299
    def stored(job):
        return cache_file(p,usi_of(job["key"],job["scan"])).exists()
    actin={r["key"] for r in records if r["class"]=="actin" and stored(r)}
    chosen=set()
    for job in sorted(records,key=lambda r:(r["z"]!=2,r["index"])):
        if job["class"]=="actin" and job["key"] not in actin:
            chosen.add(job["index"])
            actin.add(job["key"])
    def priority(job):
        if job["index"] in (22,29,49,57,101,174): return 0
        if job["class"]=="unassigned":return 1
        if job["index"] in chosen: return 2
        return 3 if job["class"]=="actin" else 4
    def one(job):
        ok=retrieve(p,usi_of(job["key"],job["scan"]))
        if ok:publish(p,[job])
        print("done" if ok else "unavailable",job["index"],flush=True)
        return ok
    publish(p,records)
    missing=[r for r in sorted(records,key=priority) if not stored(r)]
    print(len(missing),"requests remaining",flush=True)
    with ThreadPoolExecutor(max_workers=limit)as pool:
        list(pool.map(one,missing))
    publish(p,records)
    print(sum(stored(r)for r in records),"of",len(records),"available",flush=True)


if __name__=="__main__":
    resume(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 8)
