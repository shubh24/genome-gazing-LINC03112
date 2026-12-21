"""Check the PRO-seq files. The six runs may not give six independent track estimates."""
from tracks import samples,cache,fetch
import pyBigWig,json,csv
from concurrent.futures import ProcessPoolExecutor
def one(r):
    gsm=r['sample_alias']
    txt=fetch(gsm,'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+gsm+'&targ=self&form=text&view=full').read_text()
    assert '!Sample_title = '+r['sample_title'] in txt and 'hg19' in txt
    lines=[x.split(' = ')[1] for x in txt.splitlines() if x.startswith('!Sample_supplementary_file_')]
    result=[]
    for s in lines:
        url=s.replace('ftp://','https://')
        if not url.endswith('.bw'):
            print(gsm,url)
            continue
        q=cache/(url.split('/')[-1]+'.json')
        if not q.exists():
            with pyBigWig.open(url) as f:
                assert f.chroms('chrX')==155270560
                d=dict(header=f.header(),X=f.intervals('chrX',2484000,2528000) or [],Y=f.intervals('chrY',2434000,2478000) or [])
            q.write_text(json.dumps(d))
        d=json.loads(q.read_text())
        vals=[]
        for s in ('X','Y'):
            z=50000 if s=='Y' else 0
            for u,v in [(2502066,2502195),(2501884,2502652),(2502401,2502902),(2526973,2527474),(2484070,2485333)]:
                vals.append(round(sum(max(0,min(b+z,v)-max(a+z,u))*h for a,b,h in d[s])/(v-u),7))
        print(gsm,url.split('/')[-1],d['header']['sumData'],vals,flush=True)
        result.append([gsm,r['run_accession'],r['sample_title'],*vals,url])
    return result
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:
        rows=list(pool.map(one,samples('SRP321649')))
    with open('nascent.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['sample','run','title',*[c+'_'+s for c in ('X','Y') for s in ('target','first','start_window','other_start_window','shared')],'source'])
        for group in rows:w.writerows(group)
