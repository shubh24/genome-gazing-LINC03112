"""Check genotype labels and the authors' counts for the same six H9 samples."""
import csv,gzip,hashlib
from tracks import fetch
from pathlib import Path
with open('npc.csv') as f:
    rows=[r for r in csv.DictReader(f) if r['title'].startswith(('NPC_RING1-/-','NPC_wildtype'))]
assert len(rows)==6
with open('h9_author.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    genes=['RING1','RNF2','PAX6','SOX1','DHRSX','LINC03112','LOC101928092']
    w.writerow(['sample','run','title','genotype','suffix',*genes,'sha256','source'])
    for row in rows:
        gsm=row['sample']
        txt=fetch(gsm,'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+gsm+'&targ=self&form=text&view=full').read_text()
        assert '!Sample_title = '+row['title'] in txt and 'H9 Human Embryonic Stem' in txt
        assert 'treatment: Normal growth conditions' in txt
        genotype=next(l.split('genotype: ')[1] for l in txt.splitlines() if 'genotype: ' in l)
        assert ('Homozygous RING1 Knockout' in genotype)==('RING1-/-' in row['title'])
        url=next(l.split(' = ')[1] for l in txt.splitlines() if l.startswith('!Sample_supplementary_file_1')).replace('ftp:','https:')
        p=fetch(gsm+'.gz',url)
        with gzip.open(p,'rt') as g:
            t={r[0]:int(r[1]) for r in csv.reader(g,delimiter='\t') if r[0] in genes}
        suffix=url.split('ReadsPerGene')[0][-1]
        vals=[gsm,row['run'],row['title'],genotype,suffix,*[t.get(g,'') for g in genes],hashlib.sha256(p.read_bytes()).hexdigest(),url]
        print(vals[:12])
        w.writerow(vals)
