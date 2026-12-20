"""Check Kdm2b exon 13 inclusion in the same RNA libraries using exact junctions."""
from pathlib import Path
import csv, json, hashlib, subprocess as sp, sys, shutil, tempfile, time, concurrent.futures as cf
from collections import Counter
D = Path(__file__).resolve().parent
archive = Path(sys.argv[1]).resolve()
ref = Path(sys.argv[2]).resolve()
url = 'https://api.genome.ucsc.edu/getData/sequence?genome=mm10;chrom=chr5;start=122883318;end=122921471'
if not ref.exists():
    sp.run(['curl','-fsSL','--retry','3',url,'-o',str(ref)],check=True)
record = json.loads(ref.read_text())
assert (record['genome'],record['chrom'],record['start'],record['end']) == ('mm10','chr5',122883318,122921471)
g = record['dna'].upper()
assert len(g)==record['end']-record['start']
assert hashlib.sha256(g.encode()).hexdigest()=='fafa481a339bc93a9d8d62811a3430f106d01616414db22716ecec11c4172913'
def rc(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def exon(a,b):
    return rc(g[a-record['start']:b-record['start']])
e12,e13,e14 = [exon(a,b) for a,b in ((122921384,122921471),(122888529,122888754),(122883318,122883462))]
joins = {'j12_13':e12[-15:]+e13[:15], 'j13_14':e13[-15:]+e14[:15], 'j12_14':e12[-15:]+e14[:15]}
assert all(w not in g and rc(w) not in g for w in joins.values())
dump = shutil.which('vdb-dump') or str(D.parents[2]/'aws-runs/vdb-dump')
samples = {r['run']:r for r in csv.DictReader(open(D/'samples.csv'))}
def analyze(run):
    out = archive/(run+'.junctions.json')
    sample = samples[run]
    n = int(sample['pairs'])
    if out.exists():
        row = json.loads(out.read_text())
        assert row['run']==run and row['pairs']==n
        return row
    counts = Counter()
    with sp.Popen([dump,str(archive/run),'-C','READ','-f','tab'],stdout=sp.PIPE) as vdb:
        r = sp.run([str(tmp/'scan'),str(tmp/'keys')],stdin=vdb.stdout,stdout=sp.PIPE,stderr=sp.PIPE)
        vdb.stdout.close()
        assert vdb.wait()==0 and r.returncode==0,(r.returncode,r.stderr)
    assert r.stderr.decode().splitlines()[-1]=='total '+str(n),r.stderr
    for line in r.stdout.decode().splitlines():
        spot,flags,s = line.split()
        assert len(s)==300 and 0<int(spot)<=n
        reads=(s[:150],s[150:],rc(s[:150]),rc(s[150:]))
        hits={label for label,w in joins.items() if any(w in read for read in reads)}
        counts.update(hits)
        if hits & {'j12_13','j13_14'}:
            counts.update(['either_inclusion'])
    row = dict(run=run,tissue=sample['tissue'],group=sample['group'],pairs=n,
               **{k:counts[k] for k in [*joins,'either_inclusion']})
    out.write_text(json.dumps(row)+'\n')
    print(row,flush=True)
    return row
with tempfile.TemporaryDirectory(dir=archive) as td, cf.ThreadPoolExecutor(2) as workers:
    tmp = Path(td)
    src = (D/'../../development/pairscan.c').read_text()
    assert 'len!=98&&len!=100' in src
    (tmp/'scan.c').write_text(src.replace('len!=98&&len!=100','len!=300'))
    sp.run(['cc','-O3',str(tmp/'scan.c'),'-o',str(tmp/'scan')],check=True)
    with open(tmp/'keys','w') as f:
        for w in joins.values():
            for orientation in (w,rc(w)):
                print(1,orientation[4:25],file=f)
    tasks = {}
    for i in range(720):
        for r in csv.DictReader(open(D/'manifest.csv')):
            run = r['run']
            if run in samples and run not in tasks and r['md5'] and r['url']:
                assert (archive/run).stat().st_size==int(r['bytes'])
                tasks[run]=workers.submit(analyze,run)
        if len(tasks)==len(samples): break
        time.sleep(5)
    assert len(tasks)==len(samples)==14
    rows = [tasks[key].result() for key in samples]
    with open(D/'junctions.csv','w',newline='') as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
