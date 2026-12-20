"""Check GSE222464 sample identities and AWS metadata against the public archives."""
from pathlib import Path
import csv,json,subprocess,tempfile,sys
tmp=tempfile.TemporaryDirectory()
d=Path(sys.argv[1] if len(sys.argv)>1 else tmp.name)
def fetch(key,url):
    p=d/key
    if not p.exists():
        subprocess.run(['curl','-fsSL','--retry','3',url,'-o',str(p)],check=True)
    return p.read_text()
data=fetch('study.tsv','https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA922155&result=read_run&fields=run_accession,sample_title,sample_alias,experiment_title,read_count,base_count,library_layout,sra_bytes,sra_md5,fastq_bytes,fastq_md5&format=tsv')
rows=[]
for r in csv.DictReader(data.splitlines(),delimiter='\t'):
    if not r['sample_title'].startswith('P0_HP_Rnf2_'):continue
    run,gsm=r['run_accession'],r['sample_alias']
    txt=fetch(gsm+'.txt','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+gsm+'&targ=self&form=text&view=full')
    assert '!Sample_series_id = GSE222464' in txt and '!Sample_title = '+r['sample_title'] in txt
    details=dict(x.split(' = ')[1].split(': ',1) for x in txt.splitlines() if x.startswith('!Sample_characteristics_ch1 ='))
    assert details['time']=='postnatal Day 0' and details['tissue']=='Hippocampus'
    assert details['treatment']=='Rnf2-'+r['sample_title'].split('_')[3]
    f=next(x for x in json.loads(fetch(run+'.json','https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc='+run))['result'][0]['files'] if x['type']=='sra')
    url=next(y['link'] for y in f['locations'] if y['service']=='s3')
    assert f['name']==run and int(r['base_count'])==300*int(r['read_count']) and r['library_layout']=='PAIRED'
    rows.append([gsm,run,r['sample_title'],details['genotype'],r['read_count'],f['size'],f['md5'],url])
assert len(rows)==4
with open('manifest.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('sample run label genotype pairs bytes md5 url'.split())
    w.writerows(sorted(rows))
