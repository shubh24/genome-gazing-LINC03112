"""Convert the Giraldez v9 GRCz11 binary profiles to sparse bigWig files.
Read lengths from the authors' index. Use the 12-base offset in their notebook.
"""
import csv, hashlib, struct, subprocess, sys, zlib
from pathlib import Path
import numpy as np
import pyBigWig

def convert(folder, out, name, output, offset, sizes):
    file=folder/(name+'.lz4')
    target=out/('g11_'+output+'.bw')
    counts=[]
    total=0
    with subprocess.Popen(['lz4','-dc',str(file)],stdout=subprocess.PIPE) as p:
        f=p.stdout
        version,n,checksum=struct.unpack('<BII',f.read(9))
        assert version==3 and n==sum(sizes.values())
        assert checksum==zlib.adler32(struct.pack('<%dI'%len(sizes),*sizes.values()))
        with pyBigWig.open(str(target)+'.part','w') as bw:
            bw.addHeader([('chr'+k,v) for k,v in sizes.items() if k.isdecimal()],maxZooms=0)
            for k,v in sizes.items():
                for i in range(0,v,2000000):
                    amount=min(v-i,2000000)
                    a=np.frombuffer(f.read(4*amount),dtype='<f4')
                    assert a.size==amount and np.isfinite(a).all() and a.min()>=0
                    total+=amount
                    if not k.isdecimal(): continue
                    nz=np.flatnonzero(a)
                    loc=nz+i+offset
                    good=(loc>=0)&(loc<v)
                    x=loc[good].astype(np.uint32)
                    y=a[nz[good]]
                    if len(x):
                        bw.addEntries('chr'+k,x,values=y,span=1)
                    counts.append((len(x),float(y.sum(dtype=np.float64)),len(nz)-len(x)))
        assert not f.read(1) and p.wait()==0 and total==n
    Path(str(target)+'.part').replace(target)
    with pyBigWig.open(str(target)) as reader:
        stats=reader.header()
        assert stats['nBasesCovered']==sum(c[0] for c in counts)
    return name,offset,version,n,checksum,sum(c[0] for c in counts),sum(c[1] for c in counts),sum(c[2] for c in counts),target.name

if __name__=='__main__':
    folder,out=map(Path,sys.argv[1:3])
    with open('g11_sources.csv') as tab:
        for r in csv.DictReader(tab):
            with (folder/r['file']).open('rb') as f:
                assert hashlib.file_digest(f,'sha256').hexdigest()==r['sha256']
    sizes={k:int(v) for k,v in (s.split() for s in (folder/'sizes').read_text().splitlines())}
    assert len(sizes)==993 and sum(k.isdecimal() for k in sizes)==25
    rows=[]
    for k,s in [('rpf_48h','48h'),('mrna_r0_48h','rna')]:
        for direction,sign,d in [('plus',1,'fwd'),('minus',-1,'rev')]:
            row=convert(folder,out,k+'_'+direction,s+'_'+d,sign*12 if s=='48h' else 0,sizes)
            print(row,flush=True)
            rows.append(row)
    with open('g11_tracks.csv','w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('file shift version bases length_adler32 nonzero_chr1_25 signal_chr1_25 shifted_off_end output'.split())
        w.writerows(rows)
