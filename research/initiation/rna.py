from helpers import *
from fetch import info,md5,ThreadPoolExecutor,as_completed
import subprocess,time,hashlib
vdb=Path(sys.argv[2]).resolve()
meta={r['run_accession']:r for r in csv.DictReader((root/'ena.tsv').open(),delimiter='\t') if r['sample_title'].startswith(('RNA_6h_KCl_DMSO_','RNA_6h_KCl_Harringtonin_'))}
assert sorted(meta)==['SRR191650'+str(k) for k in range(59,65)]
def extract(k):
    p=root/k
    out=root/(k+'.rna')
    log=root/(k+'.rna.log')
    if not out.exists():
        for i in range(600):
            if p.exists():break
            time.sleep(3)
        m=info(k)
        assert p.stat().st_size==m['size'] and md5(p)==m['md5']
        tmp=out.with_suffix('.working')
        with tmp.open('wb') as f,log.open('wb') as e:
            vd=subprocess.Popen([str(vdb),str(p),'-C','READ','-f','tab'],stdout=subprocess.PIPE,stderr=e)
            scan=subprocess.run([str(root/'rna'),str(root/'refs.tsv')],stdin=vd.stdout,stdout=f,stderr=e)
            vd.stdout.close()
            assert vd.wait()==0 and scan.returncode==0
        tmp.rename(out)
    n,b,hits=map(int,next(l for l in log.read_text().splitlines() if l.startswith('rna ')).split()[1:])
    print(k,n,b,hits,flush=True)
    assert n==int(meta[k]['read_count']) and b==int(meta[k]['base_count'])
    assert hits==len(out.read_text().splitlines())
with ThreadPoolExecutor(4) as pool:
    jobs=[pool.submit(extract,k) for k in sorted(meta)]
    for j in as_completed(jobs):j.result()
idx,_=indexes()
gene,z,seq=next(refs())
regions={'first':(0,len(seq)),'A':(z,z+129),'B_center':(z-106-64,z-106+65),'before':(z-106,z),'after':(z+129,z+129+169)}
rows=[]
for k,r in sorted(meta.items()):
    m=info(k);total=int(r['read_count']);counts=Counter()
    p=root/(k+'.rna')
    for row in p.read_text().splitlines():
        i,s=row.split()
        for sign,read in [('+',s),('-',rc(s))]:
            labels=set()
            for j in range(len(read)-30):
                j0=seq.find(read[j:j+31])
                if j0<0:continue
                key=read[j+5:j+26]
                if key not in idx or idx[key][0]!='LINC03112':continue
                labels.update(g for g,(a,b) in regions.items() if a<=j0 and j0+31<=b)
            for g in labels:counts[g,sign]+=1
    row=[k,r['sample_alias'],'solvent' if 'DMSO' in r['sample_title'] else 'treated',r['sample_title'][-1],total,r['base_count'],m['size'],m['md5'],hashlib.sha256(p.read_bytes()).hexdigest()]
    for g in regions:
        a,b=counts[g,'+'],counts[g,'-']
        row.extend([a,b,round((a+b)*1e6/total,5)])
    rows.append(row)
save('rna','run sample arm repeat reads bases bytes md5 hits_sha256 '+' '.join(g+'_'+c for g in regions for c in ('forward','reverse','rpm')),rows)
