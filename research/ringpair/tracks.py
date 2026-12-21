"""Read normalized hg19 RNA signal. Run from this directory. Use a fresh temporary folder."""
from pathlib import Path
import sys,subprocess,json,csv,hashlib,concurrent.futures,time
import pyBigWig
cache=Path(sys.argv[1])
cache.mkdir(exist_ok=True,parents=True)
series={'SRP321650':'GSE175676','SRP132194':'GSE110142','SRP159677':'GSE119538','SRP119523':'GSE104690'}
def fetch(name,url):
    f=cache/name
    if not f.exists():
        subprocess.run(['curl','-fsSL','--retry','3',url,'-o',str(f)],check=True)
    return f
def samples(project):
    url='https://www.ebi.ac.uk/ena/portal/api/filereport?accession='+project+'&result=read_run&fields=run_accession,sample_title,sample_alias,read_count,base_count,library_strategy,library_layout,library_selection,instrument_model&format=tsv'
    return sorted(csv.DictReader(fetch(project,url).open(),delimiter='\t'),key=lambda x:x['sample_alias'])
def download_table(gse):
    return fetch(gse+'.gz',f'https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/{gse[:-3]}nnn/{gse}_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz')
def track(s):
    gsm=s['sample_alias']
    run=s['run_accession']
    txt=fetch(gsm,'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+gsm+'&targ=self&form=text&view=full').read_text()
    assert '!Sample_title = '+s['sample_title'] in txt and 'hg19' in txt and 'HEK293FT' in txt
    assert s['library_layout']=='PAIRED' and int(s['base_count'])==300*int(s['read_count'])
    attrs=dict(x.split(' = ',1)[1].split(': ',1) for x in txt.splitlines() if x.startswith('!Sample_characteristics_ch1'))
    url=next(x.split(' = ')[1] for x in txt.splitlines() if x.startswith('!Sample_supplementary_file_') and x.endswith('.bw')).replace('ftp://','https://')
    p=cache/(run+'.json')
    if not p.exists():
        for attempt in range(3):
            try:
                with pyBigWig.open(url) as f:
                    assert f.chroms('chrX')==155270560 and f.chroms('chrY')==59373566
                    d={'url':url,'sumData':f.header()['sumData']}
                    for ch,offset in [('chrX',0),('chrY',50000)]:
                        d[ch]=f.intervals(ch,2484000-offset,2527300-offset) or []
                p.write_text(json.dumps(d)+'\n')
                break
            except RuntimeError:
                if attempt==2:raise
                time.sleep(2)
    print(run,attrs.get('sirna'),attrs.get('knockout'),flush=True)
    return [gsm,run,s['sample_title'],attrs.get('sirna',''),attrs.get('knockout',''),s['read_count'],url]
if __name__=='__main__':
    for key,a,b in [('target',2584026,2584154),('first',2583844,2584611),('shared',2566030,2567292),('alternate',2609106,2609183)]:
        locus=f'{a}..{b}'
        f=fetch(locus+'.json',f'https://rest.ensembl.org/map/human/GRCh38/X:{locus}:1/GRCh37?content-type=application/json')
        item,=json.loads(f.read_text())['mappings']
        m=item['mapped']
        assert m['strand']==1 and m['seq_region_name']=='X' and m['start']==a-81959 and m['end']==b-81959
    rows=samples('SRP321650')
    assert len(rows)==22
    with concurrent.futures.ProcessPoolExecutor(3) as pool:
        out=list(pool.map(track,rows))
    with open('hek_sources.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('sample run title siRNA knockout pairs url'.split())
        w.writerows(out)
    for s,gse in series.items():
        samples(s)
        download_table(gse)
