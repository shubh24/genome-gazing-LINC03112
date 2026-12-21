"""Check which slice spectra have one or more PASEF precursor identifiers."""
from survey import ROOT, read, write
from pathlib import Path
import sys
import json
import csv
from collections import Counter

def mapping(w):
    archive=json.load(open(w/'PXD040890_0.json'))
    files=[r['fileName'] for r in archive]
    assert len(archive)==36
    assert len([x for x in files if x.endswith('.d.zip')])==32
    assert not any(x.lower().endswith(('.mgf','.mzml','.mzxml')) for x in files)
    out=[];selected=[]
    for ar in ('MQ_NM','MQ_MP'):
        with (w/(ar+'_accumulatedMsmsScans.txt')).open() as f:
            label=next(f).rstrip('\n').split('\t')
            relevant={(int(r['run']),int(r['index'])):r for r in read(ROOT/'slice_masses.csv') if r['source']==ar and r['status']=='unassigned'}
            ids=label.index('PASEF precursor IDs');runs={};seen=0
            for line in f:
                a=line.split('\t')
                n=runs.setdefault(a[0],len(runs)+1)
                key=(n,int(a[1]))
                if key not in relevant:continue
                m=relevant.pop(key)
                info=[int(t) for t in a[ids].split(';') if t.strip()]
                assert abs(float(a[label.index('Mass')])-float(m['mass_Da']))<.000001
                out.append([ar,*key,len(info),int(int(a[1]) in info)])
                if len(info)==1 and seen<1:
                    selected.append([ar,n,key[1],a[0],info[0],float(a[label.index('m/z')]),int(m['z']),float(a[label.index('Precursor retention time')])])
                    seen+=1
            assert not relevant
    write('mapping','source run combined_scan precursor_ids scan_is_precursor',out)
    print(Counter(t[3] for t in out),sum(t[4]for t in out))
    print('single representative rows',[(x[0],x[1],x[2],x[4]) for x in selected])
    (w/'selected.json').write_text(json.dumps(selected))
if __name__=='__main__':mapping(Path(sys.argv[1]))
