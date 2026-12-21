"""Check conversion of the two A regions against the unshifted public files."""
import csv,lzma,sys
from pathlib import Path

def tab(name):
    with open(name) as f:
        return list(csv.DictReader(f))

def calculate(p,out):
    import pyBigWig,numpy as np,subprocess
    raw=list(csv.DictReader(lzma.open(p/'studies.xz','rt')))
    with open('g11_samples.csv','w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['sample','PMID','runs','run_list'])
        for r in raw:
            if r['sample'] not in ('rpf_48h','mrna_r0_48h'):continue
            runs=r['sra_runs'].split(',')
            assert len(runs)==len(set(runs))
            w.writerow([r['sample'],r['manuscript'].split(';')[1],len(runs),' '.join(runs)])
    offset={}; pos=0
    for line in (p/'sizes').read_text().splitlines():
        name,n=line.split()
        offset['chr'+name]=pos
        pos+=int(n)
    targets=[r for r in tab('../animalstarts/sequences.csv') if r['assembly']=='danRer11']
    with open('g11_loci.csv','w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['record','chr','first','length','signal_positions','units','offsets_from_A'])
        for r in tab('g11_tracks.csv'):
            p1=subprocess.Popen(['lz4','-dc',str(p/(r['file']+'.lz4'))],stdout=subprocess.PIPE)
            cursor=0
            with pyBigWig.open(str(out/r['output'])) as track:
                for target in sorted(targets,key=lambda t:offset[t['chr']]):
                    k=target['chr']
                    start=int(target['first'])-1
                    loc=9+4*(offset[k]+start-int(r['shift']))
                    while cursor<loc:
                        chunk=p1.stdout.read(min(1024*1024,loc-cursor))
                        assert chunk
                        cursor+=len(chunk)
                    a=np.frombuffer(p1.stdout.read(129*4),'<f4')
                    cursor+=129*4
                    b=np.nan_to_num(track.values(k,start,start+129,numpy=True))
                    assert np.array_equal(a,b)
                    w.writerow([r['file'],k,start+1,len(a),np.count_nonzero(a),float(a.sum()),' '.join(map(str,np.flatnonzero(a)))])
            while chunk:=p1.stdout.read(1024*1024):
                cursor+=len(chunk)
            assert p1.wait()==0 and cursor==9+4*pos

def check():
    tracks=tab('g11_tracks.csv')
    assert len(tracks)==4
    assert all(int(r['bases'])==1373471384 and int(r['length_adler32'])==3785897280 and int(r['shifted_off_end'])==0 for r in tracks)
    assert [int(r['shift']) for r in tracks]==[12,-12,0,0]
    assert {r['sample']:(r['PMID'],r['runs']) for r in tab('g11_samples.csv')}=={'rpf_48h':('24705786','93'),'mrna_r0_48h':('26896445','1')}
    rows=tab('g11_loci.csv')
    assert len(rows)==8
    for r in rows:
        offsets=list(map(int,r['offsets_from_A'].split()))
        assert int(r['length'])==129 and all(0<=x<129 for x in offsets)
        assert len(set(offsets))==int(r['signal_positions'])
        if r['record'].startswith('rpf'):
            assert offsets==([110] if r['record'].endswith('plus') and r['chr']=='chr1' else [])
    print('E116 verified GRCz11 profile summaries and sample links')

if __name__=='__main__':
    if len(sys.argv)>1:
        calculate(*map(Path,sys.argv[1:]))
    check()
