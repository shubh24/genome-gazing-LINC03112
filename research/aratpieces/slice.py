"""Inspect the MaxQuant ion mobility scan table in each of the two slice sets."""
from pathlib import Path
import struct
import zipfile
import zlib
import sys
from collect import ZS,fetch
def source(w,ar,name='accumulatedMsmsScans'):
    base,size=ZS[ar]
    url=base+ar+'.zip'
    with zipfile.ZipFile(w/(ar+'.end')) as z:
        info=z.getinfo(ar+'/txt/'+name+'.txt')
        key=ar+'_'+name
        start=info.header_offset+size-65536
        b=fetch(url,w/(key+'.head'),start,8192)
        skip=30+sum(struct.unpack('<HH',b[26:30]))
        raw=zlib.decompressobj(-15).decompress(b[skip:]);print(key,info.compress_size,raw.splitlines()[0],raw.splitlines()[1][:480],flush=True)
if __name__=='__main__':
    work=Path(sys.argv[1]);source(work,'MQ_NM');source(work,'MQ_NM','pasefMsmsScans')

def calculate(w):
    import math
    from collections import Counter
    from survey import forms,write,read,CONTROL,getproteins,canon
    from bisect import bisect_left
    groups=forms()
    expected=sorted((r[-1],i) for i,r in enumerate(groups))
    proteins=getproteins(w)
    controls={g:canon(proteins[id]) for g,id in CONTROL.items()}
    totals=[];matches=[];candidates=[];ctl=[]
    for ar in ('MQ_MP','MQ_NM'):
        path=w/(ar+'_accumulatedMsmsScans.txt')
        if not path.exists():raise FileNotFoundError(path)
        buckets=Counter()
        with path.open() as f:
            labels=next(f).rstrip('\n').split('\t')
            ix=[labels.index(k) for k in ('Raw file','Mass','Charge','Identified','Reverse','Sequence','Scan number')]
            runs={};cnt=Counter();ct=Counter();candidates_ar=[]
            for row in f:
                arr=row.split('\t')
                run,m,z,iden,rev,seq,scan=[arr[i] for i in ix]
                r=runs.setdefault(run,len(runs)+1)
                cnt[r,'all']+=1
                mass=float(m);z=int(z)
                if not math.isfinite(mass) or mass<=0 or not 2<=z<=8:continue
                seq=seq.strip()
                status='decoy' if rev=='+' else ('assigned' if iden=='+' and seq else 'unassigned')
                cnt[r,'usable']+=1
                cnt[r,status]+=1
                if status=='assigned' and len(seq)>=7:
                    for g,prot in controls.items():
                        if canon(seq) in prot:ct[r,g]+=1
                j=bisect_left(expected,(mass/(1+5e-6),))
                if j>=len(expected):continue
                target,i=expected[j];ppm=(mass/target-1)*1e6
                if abs(ppm)>5:continue
                cnt[r,'hits']+=1
                buckets[i,status]+=1
                candidates_ar.append([ar,r,int(scan),i,z,round(mass,7),round(ppm,5),status,seq])
            assert len(runs)==16
            for r in range(1,17):
                totals.append([ar,r,*(cnt[r,s] for s in ['all','usable','assigned','decoy','unassigned','hits'])])
            for i,(part,seq,_,_,_) in enumerate(groups):
                c=[buckets[i,s] for s in ['assigned','decoy','unassigned']]
                matches.append([ar,i,part,sum(c),*c,len(set(r[1] for r in candidates_ar if r[3]==i))])
            for gene in controls:
                ctl.append([ar,gene,sum(ct[r,gene] for r in runs.values()),sum(ct[r,gene]>0 for r in runs.values())])
            candidates.extend(candidates_ar)
    write('slice_runs','source run scans usable assigned decoy unassigned hits',totals)
    write('slice_forms','source form piece hits assigned decoy unassigned runs',matches)
    write('slice_masses','source run index form z mass_Da ppm status suggestion',candidates)
    write('slice_controls','source gene assigned_scans runs',ctl)
    for ar in ('MQ_MP','MQ_NM'):
        print(ar,[sum(r[i] for r in totals if r[0]==ar) for i in range(2,8)])
if __name__=='__main__':calculate(Path(sys.argv[1]))
