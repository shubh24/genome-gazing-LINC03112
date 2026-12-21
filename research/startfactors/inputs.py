"""Download public references and individual FANTOM5 CAGE intervals."""
import csv, json, gzip, hashlib, re, subprocess, time, sys
from pathlib import Path

projects = {'SRP056822':'GSE67528','SRP124299':'GSE106589'}
checks = ['MAP2','DCX','MKI67','SOX2']

def rows(p):
    with open(p) as f:
        return list(csv.DictReader(f))

def save(file,columns,data):
    with open(file+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(data)

def candidates():
    starts = {r['label']:int(r['marked_base']) for r in rows('../synthesis/peaks.csv')}
    chosen={}
    dist=[]
    for r in rows('../regulators/peaks.csv'):
        p=r['protein']
        category='stem' if r['sample']=='H1-hESC' else 'neural'
        for label,pos in starts.items():
            if (label=='other')!=(r['model']=='without'):continue
            delta=max(int(r['peak_start0'])+1-pos,pos-int(r['peak_end']),0)
            if delta<=(0 if category=='stem' else 500):
                chosen[p]=category
                dist.append([p,category,label,pos,r['experiment'],r['file'],r['peak_start0'],r['peak_end'],delta])
    for p in ['RNF2','KDM2B']:chosen.setdefault(p,'prior')
    for p in checks:chosen[p]='control'
    return chosen,dist

def models(root):
    chosen,dist=candidates()
    with gzip.open(root/'mane.gz','rt') as f:
        data={}
        for r in csv.DictReader(f,delimiter='\t'):
            g=r['symbol']
            if g not in chosen or r['MANE_status']!='MANE Select':continue
            pos=int(r['chr_start'] if r['chr_strand']=='+' else r['chr_end'])
            ch=int(r['GRCh38_chr'].split('_')[1].split('.')[0])
            chrom='chr'+({23:'X',24:'Y'}.get(ch,str(ch)))
            if ch>24:
                assert g=='POLR2A'
                rr=[v for v in json.loads((root/'pol.json').read_text())['ncbiRefSeqCurated']
                    if v['name2']==g and v['name']==r['RefSeq_nuc']]
                assert len(rr)==1 and rr[0]['strand']==r['chr_strand']=='+'
                pos,chrom=rr[0]['txStart']+1,rr[0]['chrom']
            assert g not in data
            data[g]=(g,chosen[g],r['#NCBI_GeneID'].split(':')[1],r['RefSeq_nuc'],chrom,pos,r['chr_strand'])
    assert set(data)==set(chosen)
    return dict(sorted(data.items())),dist

def tracks(root):
    obj=json.loads((root/'list.json').read_text())['hg38']['TSS_activity_TPM']
    assert obj['dataVersion']=='FANTOM5 reprocessed7'
    t={}
    for name,r in obj.items():
        if not isinstance(r,dict) or 'category=Human_iPS_to_neuron_wt_2 ' not in r.get('subGroups',''):continue
        day,rep=re.search('day([0-9]+), rep([0-9]+)',r['longLabel']).groups()
        t[int(day),int(rep),'-' if name.endswith('rev') else '+']=name
    assert len(t)==24
    return t

def get(p,url):
    if p.exists():return
    b=subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','90',url])
    if p.suffix=='.json':assert 'error' not in json.loads(b)
    p.write_bytes(b)
    time.sleep(.22)

def fetch(root):
    root.mkdir(parents=True,exist_ok=True)
    urls={'mane.gz':'https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz',
          'pol.json':'https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom=chr17;start=7000000;end=7800000',
          'list.json':'https://api.genome.ucsc.edu/list/tracks?genome=hg38'}
    for s,g in projects.items():
        urls[g+'.gz']=f'https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/{g[:-3]}nnn/{g}_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz'
        urls[s+'.tsv']=f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={s}&result=read_run&fields=run_accession,sample_alias,sample_title&format=tsv'
    for n,u in urls.items():get(root/n,u)
    data,dist=models(root)
    t=tracks(root)
    print('Models',list(data),flush=True)
    for days in [(6,12),(0,18)]:
        for g,cat,_,_,ch,pos,strand in data.values():
            for d in days:
                for rep in (1,2,3):
                    url=f'https://api.genome.ucsc.edu/getData/track?genome=hg38;track={t[d,rep,strand]};chrom={ch};start={pos-1001};end={pos+1000}'
                    get(root/f'{g}.{d}.{rep}.json',url)
    print('Downloaded intervals',len(data)*12)

if __name__=='__main__':fetch(Path(sys.argv[1]))
