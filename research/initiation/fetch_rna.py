"""Get the corresponding control and treated RNA libraries for the abundance check."""
from fetch import root,get,shutil,ThreadPoolExecutor,as_completed
if __name__=='__main__':
    assert shutil.disk_usage(root).free>15_000_000_000
    with ThreadPoolExecutor(2) as pool:
        jobs=[pool.submit(get,'SRR191650'+str(i)) for i in (59,62,60,63,61,64)]
        for job in as_completed(jobs): job.result()
