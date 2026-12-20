"""Read every pair. Retain local candidates outside Git and verify total counts."""
from pathlib import Path
import csv,json,hashlib,subprocess as sp,sys,shutil,tempfile
root=Path(__file__).resolve().parent
def scan(path):
    archive=Path(path).resolve()
    run=archive.name.removesuffix('.sra')
    meta={r['run_accession']:r for r in csv.DictReader(open(root/'runs.tsv'),delimiter='\t')}[run]
    n=int(meta['read_count'])
    assert meta['library_layout']=='PAIRED' and int(meta['base_count'])==n*300
    dump=shutil.which('vdb-dump') or str(root.parents[2]/'aws-runs/vdb-dump')
    pairs=archive.with_name(run+'.pairs')
    stats=archive.with_name(run+'.stats.json')
    with tempfile.TemporaryDirectory(dir=archive.parent) as folder:
        temp=Path(folder)
        src=(root/'../../development/pairscan.c').read_text()
        assert 'len!=98&&len!=100' in src
        (temp/'scan.c').write_text(src.replace('len!=98&&len!=100','len!=300'))
        sp.run(['cc','-O3',str(temp/'scan.c'),'-o',str(temp/'scan')],check=True)
        with open(temp/'keys','w') as keys:
            sp.run([sys.executable,'keys.py'],stdout=keys,cwd=root/'../mouse',check=True)
        with open(temp/'hits','wb') as out:
            with sp.Popen([dump,str(archive),'-C','READ','-f','tab'],stdout=sp.PIPE) as vdb:
                r=sp.run([str(temp/'scan'),str(temp/'keys')],stdin=vdb.stdout,stdout=out,stderr=sp.PIPE)
                vdb.stdout.close()
                assert vdb.wait()==0 and r.returncode==0,(r.returncode,r.stderr)
        assert r.stderr.decode().splitlines()[-1]=='total '+str(n),r.stderr
        (temp/'hits').replace(pairs)
        info=dict(run=run,pairs=n,candidates=sum(1 for x in pairs.open()),pairfile_sha256=hashlib.file_digest(pairs.open('rb'),'sha256').hexdigest())
        stats.write_text(json.dumps(info)+'\n')
        print(info,flush=True)
if __name__=='__main__':
    for path in sys.argv[1:]:scan(path)
