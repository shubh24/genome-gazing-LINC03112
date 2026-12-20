"""Run one public analysis. All participant metadata stays in the temporary folder."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse, csv, hashlib, json, os, shutil, subprocess as sp, sys
from donor_audit import analyze

HERE=Path(__file__).resolve().parent
SRC=HERE.parent
INPUT=json.loads((HERE/'inputs.json').read_text())
SNAP='https://snaptron.cs.jhu.edu'
REGION='?regions=chrX:2567293-2567294'
BOOK='https://pmc-oa-opendata.s3.amazonaws.com/PMC5738408.1/41467_2017_2330_MOESM5_ESM.xlsx'
UCSC='https://hgdownload.soe.ucsc.edu/goldenPath/rn7'


def digest(p,algo='sha256'):
    with open(p,'rb') as f:
        return hashlib.file_digest(f,algo).hexdigest()


def fetch(url,p,key=None,size=None,md5=None,partial=False):
    p=Path(p)
    cmd=['curl','-fsSL','--retry','4','--connect-timeout','30','--speed-time','90','--speed-limit','1000']
    if partial:
        cmd+=['--range',f'0-{size-1}','--max-filesize',str(size)]
    sp.run(cmd+[url,'-o',p],check=True)
    if size is not None and p.stat().st_size != int(size):
        raise RuntimeError('Length mismatch: '+p.name)
    if md5 and digest(p,'md5')!=md5:
        raise RuntimeError('MD5 mismatch: '+p.name)
    if key:
        check(p,key)


def check(p,key):
    if digest(p)!=INPUT['hashes'][key]:
        raise RuntimeError(f'Source has changed: {key}. Review the input and checksum before running.')


def scripts(source,names):
    for name in names.split():
        shutil.copyfile(SRC/source/name,Path(name))


def run(*cmd,**kwargs):
    sp.run(list(cmd),check=True,**kwargs)


def gtex():
    scripts('tissue','paired.py compare_junctions.py')
    fetch(SNAP+'/data/gtexv2/samples.tsv','samples.tsv','gt_metadata')
    fetch(SNAP+'/gtexv2/snaptron'+REGION,'nearby.tsv','gt_joins')
    lines=Path('nearby.tsv').read_bytes().splitlines(keepends=True)
    matches=[x for x in lines[1:] if x.split(b'\t')[2:5]==[b'chrX',b'2567293',b'2583843']]
    assert len(matches)==1
    Path('junction.tsv').write_bytes(lines[0]+matches[0])
    for name in ['paired.py','compare_junctions.py']:
        run(sys.executable,name)
    return ['paired_rin0.csv','paired_rin7.csv','junction_comparison.csv']


def human():
    scripts('othercells','process.py compare.py matched.py')
    source=INPUT['sra']
    fetch(source['url'],'samples.tsv',size=source['bytes'])
    assert digest('samples.tsv')==source['sha256']
    fetch(SNAP+'/srav3h/snaptron'+REGION,'nearby.tsv','sra_joins')
    fetch(BOOK,'labels.xlsx','book')
    run(sys.executable,'process.py')
    run(sys.executable,'matched.py')
    sys.path.insert(0,str(Path.cwd()))
    import process
    def cohorts():
        for r in process.read('samples.tsv'):
            if r['study'] not in ('SRP124299','SRP056822'):
                continue
            k=r['rail_id']
            m=process.joins[2583843].get(k,0)
            yield r['study'],r['sample_title'] or r['experiment_title'],r['sample_attributes'],dict(
                marker=m,all=process.total[k],two=m+process.joins[2609105].get(k,0))
    analyze(cohorts(),'labels.xlsx','donor_summary.csv')
    return ['comparison.csv','neural.csv','donor_summary.csv']


def verify_full_rat(ref):
    """Check the complete 124-row table against the full ENA archive."""
    i='SRR9596299'
    fetch(INPUT['rat'][i]['url'],'complete.gz',size=627786997,md5='c5ee6b8bdcbb234068c1e04683830b1c')
    with open('complete.gz','rb') as f:
        p=sp.run(['./exact',ref],stdin=f,capture_output=True,text=True,check=True)
    assert p.stderr.split()[1]=='31248323'
    seen={}
    observed=[]
    for line in p.stdout.splitlines():
        n,x,y,m,seq=line.split()
        group=seen.setdefault(seq,len(seen)+1)
        observed.append([i,n,x,y,m,str(group)])
    with open(HERE/'rat_full_coordinates.csv') as f:
        assert observed==list(csv.reader(f))[1:]
    Path('complete.gz').unlink()
    print('Full rat coordinates verified.')


def rat(full=False):
    scripts('pause','ctrl.py measure.py tail.py')
    fetch(UCSC+'/database/ncbiRefSeq.txt.gz','rat.tsv.gz','rat_genes')
    fetch(UCSC+'/bigZips/rn7.2bit','rn7head.2bit','rat_head',120000000,partial=True)
    fetch('https://api.genome.ucsc.edu/getData/sequence?genome=rn7;chrom=chr20;start=54422939;end=54423579','rat.json')
    dna=json.loads(Path('rat.json').read_text())['dna'].upper()
    assert hashlib.sha256(dna.encode()).hexdigest()==INPUT['hashes']['rat_seq']
    ref=dna[dna.rfind('ATGCAG'):][:129]
    run(sys.executable,'ctrl.py')
    for source,binary in [('rat_control.c','scan'),('exact.c','exact')]:
        run('cc','-O3',HERE/source,'-lz','-o',binary)
    for accession,r in sorted(INPUT['rat'].items()):
        print('Processing',accession,flush=True)
        path=Path(accession+'.gz')
        fetch(r['url'],path,size=int(r['bytes']),md5=r['prefix_md5'],partial=True)
        with path.open('rb') as f,open(accession+'.control','wb') as out:
            p=sp.run(['./scan'],stdin=f,stdout=out,stderr=sp.PIPE,check=True)
            assert p.stderr.decode().strip()==r['reads']
        with path.open('rb') as f:
            p=sp.run(['./exact',ref],stdin=f,capture_output=True,text=True)
        # Prefix ends before the gzip footer. Verify the complete record count.
        assert p.returncode in (0,1) and p.stderr.split()[1]==r['reads']
        assert len(p.stdout.splitlines())==int(r['matches'])
        Path(accession+'.target').write_text(p.stdout)
        path.unlink()
    if full:
        verify_full_rat(ref)
    Path('../../fullrat').mkdir()
    shutil.copyfile(HERE/'rat_full_coordinates.csv','../../fullrat/matches.csv')
    run(sys.executable,'measure.py')
    run(sys.executable,'tail.py')
    return ['peaks.csv','tail.csv','calibration.csv']


def reference(ch,lo,hi,path,key):
    url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text'
    fetch(f'{url}&id={ch}&seq_start={lo}&seq_stop={hi}','ref.fa')
    lines=Path('ref.fa').read_text().splitlines()
    assert lines[0].startswith('>')
    Path(path).write_text(''.join(lines[1:]).upper())
    check(path,key)


def mouse():
    scripts('othercells','long.c longalign.c align.py longreads.py longsummary.py independent.py linked_check.py test_long.py consensus.py alternative.py longreport.py')
    Path('../mouse').mkdir()
    reference('OZ077248.1',489541,497540,'../mouse/window.txt','window')
    reference('OZ077256.1',88906846,88906974,'alt.txt','alt')
    run('cc','-O3','long.c','-o','long')
    run('cc','-O3','-fPIC','-dynamiclib' if sys.platform=='darwin' else '-shared','longalign.c','-o','longalign.dylib')
    run(sys.executable,'test_long.py')
    with open('mlabels.tsv','w') as f:
        print('run_accession','sample_alias',sep='\t',file=f)
        for accession,row in sorted(INPUT['mouse'].items()):
            print(accession,row['stage'],sep='\t',file=f)
    for accession,row in sorted(INPUT['mouse'].items()):
        print('Processing',accession,flush=True)
        archive=Path(accession)
        fetch(row['url'],archive,size=row['bytes'],md5=row['md5'])
        with open(accession+'.hits','wb') as out:
            with sp.Popen(['vdb-dump',archive.resolve(),'-C','READ','-f','tab'],stdout=sp.PIPE) as p:
                q=sp.run(['./long'],stdin=p.stdout,stdout=out,stderr=sp.PIPE)
                p.stdout.close()
                assert p.wait()==q.returncode==0
        assert list(map(int,q.stderr.split()))==[row['reads'],row['bases']]
        Path(accession+'.done').write_text(accession+' '+q.stderr.decode())
        with open('align.log','a') as log:
            run(sys.executable,'align.py',accession,stdout=log)
        archive.unlink()
    for script in ['longreport.py','consensus.py','alternative.py']:
        run(sys.executable,script)
    return ['longsummary.csv','linked.csv','anchors.csv','crosscheck.csv','consensus.csv',
            'template_check.csv','upstream.csv','mouse_long.md']


if __name__=='__main__':
    if not __debug__:
        sys.exit('Run without Python optimization. The script uses assertions to check the input.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task',choices=['gtex','human','mouse','rat','rat-full'])
    parser.add_argument('output',type=Path,help='New folder for results')
    args=parser.parse_args()
    out=args.output.resolve()
    if out.exists():
        sys.exit('Choose an unused output directory.')
    prior=Path.cwd()
    os.environ['PYTHONHASHSEED']='0'
    with TemporaryDirectory() as tmp:
        wd=Path(tmp)/'research'/'work'
        wd.mkdir(parents=True)
        os.chdir(wd)
        try:
            outputs=rat(full=True) if args.task=='rat-full' else globals()[args.task]()
            out.mkdir(parents=True)
            for name in outputs:
                shutil.copyfile(name,out/name)
        finally:
            os.chdir(prior)
