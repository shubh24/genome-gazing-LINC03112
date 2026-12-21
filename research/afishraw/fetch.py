"""Acquire one public SRA archive and reference files, with integrity checks."""
from concurrent.futures import ThreadPoolExecutor
import subprocess,hashlib,os,sys,csv,time,shutil
from pathlib import Path
WORK=Path(sys.argv[1]) if len(sys.argv)>1 else None
RUN='SRR836199'
URL='https://sra-pub-run-odp.s3.amazonaws.com/sra/'+RUN+'/'+RUN
MD5='2788d1489b13d5bab321bac4ece79970'
SIZE=3725212992
BLOCK=16777216

def download(url,opt):
    subprocess.run(['curl','-fsSL','--connect-timeout','12','--retry','2','--max-time','180',*opt,url],check=True)

def filehash(p,alg):
    with p.open('rb') as f:
        return hashlib.file_digest(f,alg).hexdigest()

def references():
    for r in csv.DictReader(open('../afishreading/sources.csv')):
        if r['file'] in ('danRer7.ref.gz','danRer7.2bit'):
            p=WORK/r['file']
            if not p.exists():
                download(r['url'],['--max-filesize',r['bytes_or_DNA_letters'],'-o',str(p)])
            assert filehash(p,'sha256')==r['sha256']
            print('Verified',r['file'],flush=True)

def archive():
    if not (WORK/RUN).exists():
        tmp=WORK/(RUN+'.part')
        td=WORK/'complete'
        td.mkdir(exist_ok=True)
        fd=os.open(tmp,os.O_RDWR|os.O_CREAT,0o600)
        os.ftruncate(fd,SIZE)
        def piece(i):
            mark=td/str(i)
            a=BLOCK*i
            stop=min(SIZE,a+BLOCK)
            if mark.is_file():
                assert hashlib.sha256(os.pread(fd,stop-a,a)).hexdigest()==mark.read_text()
                return
            part=WORK/str(i)
            if not part.exists() or part.stat().st_size!=stop-a:
                download(URL,['-r',f'{a}-{stop-1}','--max-filesize',str(stop-a),'-o',str(part)])
            data=part.read_bytes()
            assert len(data)==stop-a
            assert os.pwrite(fd,data,a)==len(data)
            mark.write_text(hashlib.sha256(data).hexdigest())
            part.unlink()
            print('Received',i,stop-a,flush=True)
        with ThreadPoolExecutor(max_workers=3) as pool:
            list(pool.map(piece,range((SIZE+BLOCK-1)//BLOCK)))
        os.close(fd)
        assert filehash(tmp,'md5')==MD5
        tmp.rename(WORK/RUN)
    else:
        assert filehash(WORK/RUN,'md5')==MD5
    print('Verified',RUN,flush=True)

if __name__=='__main__':
    WORK.mkdir(exist_ok=True)
    assert shutil.disk_usage(WORK).free>5_000_000_000
    with ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(lambda job:job(),[archive,references]))
