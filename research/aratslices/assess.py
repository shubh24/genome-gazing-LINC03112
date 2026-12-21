"""Check each spectrum against the instrument. Apply the E119 sequence test."""
import json
import hashlib
import math
import sys
from pathlib import Path
from peaks import usi
from timing import ROOT,read,write,PREV
sys.path.insert(0,str(PREV))
from survey import forms,fit

def run(w):
    jobs=json.loads((w/'jobs.json').read_bytes())
    mapping={int(r['index']):r for r in read(ROOT/'index.csv')}
    output=[];scores=[];attempts={}
    for file in ('front.log','retry.log','early.log','target.log'):
        if (w/file).exists():
            for s in (w/file).read_text().splitlines():
                i,code,size,t=s.split()
                attempts.setdefault(int(i),[]).append((code,size,t))
    write('requests','index exit_code bytes duration_s',[[k,*x] for k,v in attempts.items() for x in v])
    for r in sorted(jobs,key=lambda x:not x['peptide']):
        i=r['index'];path=w/f'peaks_{i}.json'
        m=mapping[i]
        before=[r['scan'],i,r['peptide']]
        if not path.exists():
            output.append([*before,'no_response' if i in attempts else 'no_test',*['']*6]);continue
        obj,=json.loads(path.read_bytes())
        a={k['name']:k.get('value') for k in obj['attributes']}
        dt=float(a['scan start time'])-r['time']
        dm=float(a['selected ion m/z'])-r['mz']
        z=int(a.get('charge state',0))
        ok=(obj['usi']==usi(r) and int(a['ms level'])==2 and abs(dt)<=.01 and abs(dm)<=.001 and z==r['z']==int(m['combined_z']) and abs(float(m['delta_ppm']))<=10)
        assert len(obj['mzs'])==len(obj['intensities'])
        ions=sorted([(x,y)for x,y in zip(obj['mzs'],obj['intensities']) if x>0 and y>0 and math.isfinite(x+y)],key=lambda a:-a[1])
        output.append([*before,'verified' if ok else 'mismatch',z,round(dm,8),round(dt,8),len(ions),len(path.read_bytes()),hashlib.sha256(path.read_bytes()).hexdigest()])
        if not ok or not ions:continue
        _,seq,ox,ac,mass=forms()[r['form']]
        tests=[('A',seq,ac)]
        if r['peptide']:
            assert r['mod']=='Unmodified'
            tests.append(('control',r['peptide'],0))
        for kind,s,acetyl in tests:
            for top,mz in ((50,2),(100,6)):
                score,cuts,inten,passed,matched=fit(s,acetyl,sorted(ions[:top]),z,mz)
                scores.append([r['scan'],i,kind,s,acetyl,top,cuts,round(inten,7),passed,matched])
    write('spectra','scan index known status charge delta_mz delta_s peaks bytes sha256',output)
    write('scores','scan index kind sequence acetyl top cuts fraction pass ions',scores)

if __name__=='__main__':run(Path(sys.argv[1]))
