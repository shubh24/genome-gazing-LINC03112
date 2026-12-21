"""Measure mean signal at each region and look up gene TPM in three cell lines."""
import csv,sys,json,gzip,hashlib,statistics
from pathlib import Path
from tracks import cache,samples,download_table,fetch,series
from fetch import studies
def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

# GRCh38, zero-based, half-open.
regs={'target':(2584025,2584154),'first':(2583843,2584611),'shared':(2566029,2567292),'alternate':(2609105,2609183)}
genes={'6045':'RNF2','6015':'RING1','101928092':'LINC03112','207063':'DHRSX','5460':'POU5F1','79923':'NANOG','6657':'SOX2','5080':'PAX6','6656':'SOX1','2626':'GATA4','2627':'GATA6','64321':'SOX17','6862':'TBXT','8320':'EOMES'}
ann=fetch('annot.gz','https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/annot/Human.GRCh38.p13.annot.tsv.gz')
with gzip.open(ann,'rt') as f:
    ids={x['GeneID']:x['Symbol'] for x in csv.DictReader(f,delimiter='\t') if x['GeneID'] in genes}
assert ids=={**genes,'101928092':'LOC101928092'}
hek={x['run']:x for x in csv.DictReader(open('hek_sources.csv'))}
old={x['run']:x for x in csv.DictReader(open('../brake/runs.csv'))}
out=[]
localsig=[]
hashes=[dict(name='annot.gz',sha256=sha(ann))]
for study,gse in series.items():
    p=download_table(gse)
    hashes.append(dict(name=gse+'.gz',sha256=sha(p)))
    with gzip.open(p,'rt') as f:
        data={r['GeneID']:r for r in csv.DictReader(f,delimiter='\t') if r['GeneID'] in genes}
    assert len(data)==len(genes)
    for s in samples(study):
        gsm=s['sample_alias']
        run=s['run_accession']
        if study in studies and int(run[3:]) not in studies[study]:continue
        if study=='SRP119523' and run not in old:continue
        row=dict(series=gse,sample=gsm,run=run,title=s['sample_title'],layout=s['library_layout'],spots=s['read_count'],bases=s['base_count'])
        row.update({gene:float(data[k][gsm]) for k,gene in genes.items()})
        out.append(row)
        if study=='SRP119523':continue
        author=run in hek
        p=(cache if author else cache/'coverage')/(run+'.json')
        track=json.loads(p.read_text())
        if author:assert track['url']==hek[run]['url']
        else:assert study in track['url'] and run in track['url']
        denom=1 if author else track['total']/1e9
        r={k:row[k] for k in ('series','sample','run','title')}
        r['unit']='RPGC' if author else 'per_billion_aligned_bases'
        for gene in ['RNF2','RING1','LINC03112','DHRSX']:r[gene+'_TPM']=row[gene]
        for lab,(u,v) in regs.items():
            values=[]
            for ch in ('chrX','chrY'):
                z=(81959+(50000 if ch=='chrY' else 0)) if author else 0
                t=sum(max(0,min(b+z,v)-max(a+z,u))*h for a,b,h in track[ch])/((v-u)*denom)
                values.append(t)
                if lab=='target':r['target_'+ch]=round(t,7)
            r[lab]=round(sum(values),7)
        r['source']=track['url']
        if run in old:assert abs(r['target']-float(old[run]['recipe']))<1e-6
        localsig.append(r)
assert len(out)==57 and len(localsig)==32
save('signals',localsig)
save('genes',out)
save('checksums',hashes)
summary=[]
for start,group in [(5343713,'control_siNC'),(5343717,'partial_RNF2'),(5343709,'double_siNC'),(5394426,'untreated_WT'),(5394422,'double_no_siRNA'),(5394424,'RNF2_mutant')]:
    pair=[r for r in localsig if int(r['sample'][3:]) in (start,start+1)]
    assert len(pair)==2
    v={k:round(statistics.mean(x[k] for x in pair),6) for k in [*regs,'RNF2_TPM','RING1_TPM','LINC03112_TPM','DHRSX_TPM']}
    summary.append(dict(group=group,first_sample=pair[0]['sample'],second_sample=pair[1]['sample'],n_nonzero=sum(x['target']>0 for x in pair),**v))
save('hek_summary',summary)
h1=[]
for start,name in [(2805893,'RNF2'),(2805900,'BCOR')]:
    for day in range(7):
        gsm='GSM'+str(start+day)
        row,=[r for r in out if r['sample']==gsm]
        assert name+'-R cells, day '+str(day) in row['title']
        r=old[row['run']]
        assert r['sample']==gsm
        h1.append(dict(treatment=name,day=day,sample=gsm,run=row['run'],target=float(r['recipe']),shared=float(r['shared']),**{g:row[g] for g in genes.values()}))
save('time',h1)
