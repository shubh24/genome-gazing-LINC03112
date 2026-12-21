"""Use the whole-gene TPM table to check for H9 neural precursor signal. Keep missing samples."""
from tracks import samples,download_table
import hashlib,csv,gzip
gse='GSE252447'
p=download_table(gse)
genes={'6045':'RNF2','6015':'RING1','101928092':'LINC03112','207063':'DHRSX','5080':'PAX6','6656':'SOX1'}
with gzip.open(p,'rt') as f:
    data={r['GeneID']:r for r in csv.DictReader(f,delimiter='\t') if r['GeneID'] in genes}
assert set(data)==set(genes)
print('NCBI TPM SHA256',hashlib.sha256(p.read_bytes()).hexdigest())
rows=samples('PRJNA1060671')
assert len(rows)==15
with open('npc.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['sample','run','title','pairs',*genes.values()])
    for r in rows:
        gsm=r['sample_alias']
        assert r['library_layout']=='PAIRED' and int(r['base_count'])==300*int(r['read_count'])
        w.writerow([gsm,r['run_accession'],r['sample_title'],r['read_count'],*[data[g].get(gsm,'') for g in genes]])
