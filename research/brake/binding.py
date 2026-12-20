"""Summarize author-provided bigWig signals. Use a separate process per track."""
import csv,sys,subprocess,concurrent.futures,pyBigWig
def track(n):
    gsm='GSM2805'+str(n)
    url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+gsm+'&targ=self&form=text&view=full'
    txt=subprocess.check_output(['curl','-fsSL','--retry','2',url],text=True)
    assert 'hg38' in txt
    source=next(l.split(' = ')[1] for l in txt.splitlines() if l.startswith('!Sample_supplementary_file') and l.lower().endswith(('.bigwig','.bw'))).replace('ftp://','https://')
    title=next(l.split(' = ')[1] for l in txt.splitlines() if l.startswith('!Sample_title'))
    with pyBigWig.open(source) as bw:
        assert bw.chroms('X')==156040895
        def signal(a,b):
            return round(sum((min(j,b)-max(i,a))*z for i,j,z in (bw.intervals('X',a,b) or []))/(b-a),5)
        return [gsm,title,signal(2584110,2585111),signal(2584898,2585648),signal(2608682,2609683),signal(2574610,2594611),source]
if __name__=='__main__':
    with concurrent.futures.ProcessPoolExecutor(3) as pool:
        jobs=[pool.submit(track,n) for n in [865,866,867,868,869,870,871,876,877,878,879,880,881]]
        with open('binding.csv','w',newline='') as f:
            w=csv.writer(f,lineterminator='\n');w.writerow('sample title start_window RNF2_peak other_window local20k source'.split())
            for j in jobs:
                vals=j.result();print(vals[:6],flush=True);w.writerow(vals)
