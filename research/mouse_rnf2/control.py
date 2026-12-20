"""Independent check of Rnf2 RNA loss. Read each archive a second time."""
import collections,csv,gzip,hashlib,json,shutil,subprocess as sp,sys,tempfile,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
archives=Path(sys.argv[1]).resolve()
def get(file,url):
    p=archives/file
    if not p.exists():sp.run(['curl','-fsSL','--retry','3',url,'-o',str(p)],check=True)
    return p
meta=json.load(get('ref.json','https://api.genome.ucsc.edu/getData/track?genome=mm10;track=ncbiRefSeq;chrom=chr1;start=151458003;end=151500955').open())
dna=json.load(get('rnf2.json','https://api.genome.ucsc.edu/getData/sequence?genome=mm10;chrom=chr1;start=151469397;end=151500991').open())
rna=get('rnf2.fpkm.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222464/suppl/GSE222464_P0_HP_Rnf2_gene_fpkm.txt.gz')
fpkm=next(r for r in csv.DictReader(gzip.open(rna,'rt'),delimiter='\t') if r['gene_name']=='Rnf2')
g=next(x for x in meta['ncbiRefSeq'] if x['name']=='NM_011277.3')
assert g['strand']=='-' and dna['start']==g['txStart'] and dna['end']==g['txEnd']
def rc(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
exons=[]
with open('reference.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('exon chr1_start0 end_exclusive sha256_transcript_sequence'.split())
    for a,b in reversed(list(zip(*(list(map(int,g[k].strip(',').split(','))) for k in ['exonStarts','exonEnds'])))):
        seq=rc(dna['dna'][a-dna['start']:b-dna['start']].upper())
        assert set(seq)<=set('ACGT')
        exons.append(seq)
        w.writerow([len(exons),a,b,hashlib.sha256(seq.encode()).hexdigest()])
assert len(exons)==7
targets={'exon'+str(i+1):{s[j:j+40] for j in range(len(s)-39)} for i,s in enumerate(exons)}
for i in range(7):
    for j in range(i+1,7):
        targets[f'join{i+1}_{j+1}']={exons[i][-n:]+exons[j][:40-n] for n in range(12,29)}
index=collections.defaultdict(set)
for k,words in targets.items():
    for word in words:
        index[word].add(k)
        index[rc(word)].add(k)
assert max(map(len,index.values()))==1
def run(r):
    p=archives/r['run']
    if '--wait' in sys.argv:
        until=time.monotonic()+7200
        while not p.with_suffix('.stats.json').exists():
            assert time.monotonic()<until
            time.sleep(5)
    assert p.stat().st_size==int(r['bytes']) and hashlib.file_digest(p.open('rb'),'md5').hexdigest()==r['md5']
    dump=shutil.which('vdb-dump') or str(root.parents[2]/'aws-runs/vdb-dump')
    counts=collections.Counter()
    with sp.Popen([dump,str(p),'-C','READ','-f','tab'],stdout=sp.PIPE) as vdb:
        res=sp.run([str(tmp/'scan'),str(tmp/'keys')],stdin=vdb.stdout,stdout=sp.PIPE,stderr=sp.PIPE,check=True)
        vdb.stdout.close()
        assert vdb.wait()==0 and res.stderr.decode().splitlines()[-1]=='total '+r['pairs']
    for row in res.stdout.decode().splitlines():
        s=row.split()[2]
        hits=set()
        for mate in [s[:150],s[150:]]:
            for i in range(111):
                key=mate[i:i+40]
                if key in index:hits.update(index[key])
        counts.update(hits)
    print(r['run'],counts,flush=True)
    return [r['run'],r['label'],r['pairs'],fpkm[r['label']],*[counts[k] for k in targets]]
with tempfile.TemporaryDirectory(dir=archives) as folder:
    tmp=Path(folder)
    src=(root/'../../development/pairscan.c').read_text()
    assert 'len!=98&&len!=100' in src
    (tmp/'scan.c').write_text(src.replace('len!=98&&len!=100','len!=300'))
    sp.run(['cc','-O3',str(tmp/'scan.c'),'-o',str(tmp/'scan')],check=True)
    (tmp/'keys').write_text(''.join('1 '+x+'\n' for x in sorted({s[:21] for s in index})))
    with ThreadPoolExecutor(max_workers=4 if '--wait' in sys.argv else 1) as pool:
        rows=list(pool.map(run,csv.DictReader(open('manifest.csv'))))
with open('control.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['run','label','pairs','published_Rnf2_FPKM',*targets])
    w.writerows(rows)
