"""Rebuild intermediate files in a temporary directory. No raw reads enter Git."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib, json, subprocess, sys
from archive import md5, TOTAL

def reference(work):
    rat=json.loads((work/'rn7.json').read_text())['dna'].upper()
    assert hashlib.sha256(rat.encode()).hexdigest()=='eb2844959814a20187b24a94f77840cbd1f904898478b3fddc1f1ccab6b3fbdb'
    assert hashlib.sha256(rat[:586].encode()).hexdigest()=='6851d638c358cded2aff40073f69528495f521965b1396d46853376c2e4fc1e4'
    return rat[-249:]

def scans(work):
    raw=work/'SRR9596299.fastq.gz'
    assert raw.stat().st_size==TOTAL and md5(raw)=='c5ee6b8bdcbb234068c1e04683830b1c'
    assert hashlib.sha256((work/'ctrl.tsv').read_bytes()).hexdigest()=='052a69ac16919ca1b637b8a63c0f60c76ef0cb061c09435c854fbd1da62686ac'
    ref=reference(work)
    def scan(name):
        source,args={'legacy':('../../fullrat/exact.c',[ref[60:189]]),
                     'control':('../public_methods/rat_control.c',[]),
                     'candidate':('candidate.c',[ref])}[name]
        subprocess.run(['cc','-O3',source,'-lz','-o',work/name],check=True)
        with raw.open('rb') as f, (work/(name+'.txt')).open('wb') as g:
            p=subprocess.run([work/name,*args],cwd=work,stdin=f,stdout=g,stderr=subprocess.PIPE,check=True)
        print(name,p.stderr.decode().strip(),flush=True)
        assert b'31248323' in p.stderr
        (work/(name+'.log')).write_bytes(p.stderr)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(scan,['legacy','control','candidate']))

if __name__=='__main__':
    scans(Path(sys.argv[1]).resolve())
