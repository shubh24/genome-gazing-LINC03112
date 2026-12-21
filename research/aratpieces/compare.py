"""Check both candidates against exactly the same fragment spectra."""
import csv
import sys
import json
import math
from pathlib import Path
from collections import Counter
from hashlib import sha256

from spectra import decode,usi
from survey import AA, AC, W, H, ROOT, read, write, fit, forms

ISO=1.00335484

def check(w):
    scans=json.load(open(w/'jobs.json'))
    scores=[]
    sources=[]
    models=forms()
    for i,r in enumerate(scans):
        key=usi(r)
        data=(w/f'peaks_{i}.json').read_bytes()
        spec=decode(data,key)
        attributes={a['name']:a['value'] for a in spec['attributes'] if 'value' in a}
        assert int(attributes['ms level'])==2
        dt=float(attributes['scan start time'])-60*r['rt']
        recorded=int(attributes.get('charge state',0))
        z=r['z']
        observed=(float(attributes['selected ion m/z'])-H)*z
        delta=observed-r['mass']
        step=min(range(-2,3),key=lambda k:abs(delta-k*ISO))
        err=(delta-step*ISO)/z
        strict=int(recorded==z and abs(err)<=0.025)
        peaks=sorted(((x,y) for x,y in zip(spec['mzs'],spec['intensities']) if x>0 and y>0 and math.isfinite(x+y)),key=lambda pair:-pair[1])
        sources.append([i,r['n'],r['role'],r['kind'],round(dt,5),z,recorded,step,round(err,7),strict,len(peaks),sha256(data).hexdigest()])
        assert r['mod'] in ('Unmodified','Acetyl (Protein N-term),Oxidation (M)')
        seq=r['seq'].replace('M','m') if 'Oxidation' in r['mod'] else r['seq']
        ac=int('Acetyl' in r['mod'])
        candidates=[('control' if r['role']!='A' else 'other',seq,ac)]
        if r['role']=='A':
            _,s,_,acetyl,_=models[r['idx']]
            candidates.append(('A',s,acetyl))
        for limit,hi in [(50,2),(100,6)]:
            for label,s,acetyl in candidates:
                mass=W+acetyl*AC+sum(AA[x] for x in s)
                ppm=(r['mass']/mass-1)*1e6
                off=min(range(-2,3),key=lambda k:abs(observed-k*ISO-mass))
                rawppm=(observed-off*ISO-mass)/mass*1e6
                score,n,f,passed,ions=fit(s,acetyl,sorted(peaks[:limit]),z,hi)
                both=int('b' in ions and 'y' in ions)
                scores.append([i,r['n'],r['role'],r['kind'],strict,limit,label,s.upper(),round(ppm,5),off,round(rawppm,5),int(abs(rawppm)<=10),n,len(s)-1,round(f,8),round(score,8),passed,both,ions])
    write('spectra','index run role status rt_difference_s z recorded_z isotope error_Th strict peaks sha256',sources)
    write('scores','index run role status strict top model seq ppm raw_isotope raw_ppm raw_within10 cuts possible intensity score passes both ions',scores)
    summarize()

def summarize():
    raw=list(read(ROOT/'scores.csv'))
    records=[]
    for top in ('50','100'):
        for mode in ('all','strict'):
            subset=[r for r in raw if r['top']==top and (mode=='all' or r['strict']=='1')]
            for label in ('A','other','control'):
                picked=[r for r in subset if r['model']==label]
                for group in ('all','assigned','unassigned','decoy'):
                    ss=[r for r in picked if group in ('all',r['status'])]
                    if not ss:continue
                    records.append([top,mode,label,group,len(ss),sum(int(r['raw_within10']) for r in ss),sum(int(r['passes']) for r in ss),
                                    sum(int(r['passes'])*int(r['both']) for r in ss),max(int(r['cuts']) for r in ss),max(float(r['intensity']) for r in ss)])
    write('summary','top subset model status spectra raw_within10 passed passed_both max_cuts max_intensity',records)

if __name__=='__main__':
    check(Path(sys.argv[1]))
