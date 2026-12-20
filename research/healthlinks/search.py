"""Public association lookups. Run from this folder with Python 3 and curl."""
import csv, json, subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

targets = [(v["id"],"X",v["position"],v["ref"],v["alt"]) for v in csv.DictReader(open('../natural/variants.csv')) if v["effect"] in ('start_change','early_stop','stop_loss') or v["B_change"]=='Q45*']
assert len(targets)==5
controls = [('rs429358','19','44908684','T','C'),('rs7052922','X','2581320','C','A'),('rs6641969','X','2580981','T','C'),('rs7880967','X','2587353','A','C')]

def jobs():
    for record in targets + controls:
        rs,ch,p,r,a=record
        if record in targets or ch=='19':
            yield rs,'GWAS','https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id='+rs+'&size=1'
            yield rs,'EuropePMC','https://www.ebi.ac.uk/europepmc/webservices/rest/search?query='+rs+'&format=json&pageSize=1'
            yield rs,'aliases','https://rest.ensembl.org/variation/human/'+rs+'?content-type=application/json'
        for chrom in ([ch,'23'] if ch=='X' else [ch]):
            yield rs,'FinnGen R12','https://r12.finngen.fi/api/variant/'+ '-'.join((chrom,p,r,a))

def check(job):
    rs,source,url=job
    with TemporaryDirectory() as d:
        path=Path(d)/'response'
        req=subprocess.run(['curl','-sSL','--max-time','25','--retry','1',url,'-o',str(path),'-w','%{http_code}'],capture_output=True,text=True)
        status=req.stdout
        result='unavailable'
        if req.returncode==0 and status=='200':
            data=json.loads(path.read_text())
            if source=='GWAS':result=data['page']['totalElements']
            elif source=='EuropePMC':result=data['hitCount']
            elif source=='aliases':result=' '.join(data['synonyms']) or 'none'
            elif source=='FinnGen R12':result='record' if 'regions' in data else 'inspect'
        return rs,source,status,result,url
with ThreadPoolExecutor(4) as pool:
    with open('results.csv','w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['id','source','http','result','url'])
        for row in pool.map(check,jobs()):
            w.writerow(row)
            print(*row[:4],flush=True)
