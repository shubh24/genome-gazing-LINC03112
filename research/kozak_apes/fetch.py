"""Verify sequence aliases using UCSC GenArk."""
import csv, sys, subprocess
from pathlib import Path
folder=Path(sys.argv[1])
folder.mkdir(exist_ok=True)
panel=list(csv.DictReader(open('panel.csv')))
def retrieve(name, url):
    p=folder/name
    if not p.is_file():
        args=['curl','--max-filesize','14000000','-fsSL','--connect-timeout','6','--retry','1','--max-time','12']
        d=subprocess.check_output(args+[url])
        assert d
        p.write_bytes(d)
    return p.read_bytes()
def url(acc):
    n=acc[4:13]
    return 'https://hgdownload.soe.ucsc.edu/hubs/'+acc[:3]+'/'+n[:3]+'/'+n[3:6]+'/'+n[6:]+'/'+acc+'/'+acc
def meta(row):
    acc=row['accession']
    tab=retrieve(acc+'.alias',url(acc)+'.chromAlias.txt').decode().splitlines()[1:]
    sex={}
    for line in tab:
        arr=line.split('\t')
        for v in ['X','Y']:
            if v in arr or ('chr'+v) in arr:
                if v in sex:raise ValueError((acc,v))
                sex[v]=arr[0]
    custom={'GCF_000955945.1':('Scaffold4','NW_012003945.1'),'GCF_000956065.1':('Scaffold7','NW_012017243.1'),'GCF_001604975.1':('Scaffold708','NW_016108023.1'),'GCA_021498465.1':('LG06','CM038521.1'),'GCA_023783065.1':('tarseq286','JAKFHL010000129.1'),'GCA_023748175.1':('ctg302','JAKGGE010002442.1')}
    if acc in custom:
        chrom,name=custom[acc]
        assert any(line.startswith(name+'\t') for line in tab)
        sex[chrom]=name
    return sex
