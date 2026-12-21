"""Run in a private work directory with one complete archive per sample."""
import csv, subprocess, time, sys, hashlib, os
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
from fetch import root,md5,info
vdb=Path(sys.argv[2]).resolve()
screen=root/'screen'
source=Path(__file__).resolve().parent
runs={r['run_accession']:r for r in csv.DictReader((root/'ena.tsv').open(),delimiter='\t')}
def run(k):
    db=root/k
    for _ in range(1200):
        if db.exists():break
        time.sleep(3)
    output=root/(k+'.hits')
    if output.exists():return
    m=info(k)
    assert db.stat().st_size==m['size'] and md5(db)==m['md5']
    args=[str(vdb),str(db),'-C','READ','-f','tab']
    log=root/(k+'.log')
    tmp=root/(k+'.scan')
    print('start',k,time.ctime(),flush=True)
    with tmp.open('wb') as out, log.open('wb') as err:
        pipe=subprocess.Popen(args,stdout=subprocess.PIPE,stderr=err)
        result=subprocess.run([str(screen),str(root/'refs.tsv')],stdin=pipe.stdout,stdout=out,stderr=err)
        pipe.stdout.close()
        assert pipe.wait()==0 and result.returncode==0
    summary=next(l for l in log.read_text().splitlines() if l.startswith('done '))
    assert summary.split()[1]==runs[k]['read_count']
    tmp.rename(output)
    print('complete',k,summary,time.ctime(),flush=True)
if __name__=='__main__':
    codes=sys.argv[3:] or ['SRR191650'+str(i) for i in [70,65,68,66,69,67]]
    with ThreadPoolExecutor(min(6,len(codes))) as pool:
        jobs=[pool.submit(run,k) for k in codes]
        for job in as_completed(jobs):
            job.result()
