"""Score the selected spectra against A and known tryptic sequences."""
from bisect import bisect_left
import csv
import hashlib
import json
import math
import random
import sys
from pathlib import Path
from proxi import select
from scan import AC, H, ISO, OX, RES, W, canon, write

AA={**RES,'m':RES['M']+OX}

def fit(s,ac,peaks,z,maxz):
    total=sum(AA[x] for x in s)+W+ac*AC
    prefix=ac*AC
    breaks=set()
    marked=set()
    ions=[]
    for j,ch in enumerate(s[:-1],1):
        prefix+=AA[ch]
        for series,m in [('b',prefix),('y',total-prefix)]:
            for charge in range(1,min(z,maxz+1)):
                x=H+m/charge
                i=bisect_left(peaks,(x*(1-20e-6),))
                if i<len(peaks) and peaks[i][0]<=x*(1+20e-6) and i not in marked:
                    marked.add(i)
                    breaks.add(j)
                    ions.append(series+str(j if series=='b' else len(s)-j)+'+'+str(charge))
    fraction=sum(peaks[k][1]for k in marked)/sum(t[1] for t in peaks)
    score=fraction+len(breaks)/(len(s)-1)
    passed=int(len(breaks)>=max(5,math.ceil((len(s)-1)*.6)) and fraction>=.15)
    return score,len(breaks),fraction,passed,' '.join(ions)

def shuffled(s):
    rng=random.Random('PXD027456:'+s)
    done=set()
    for i in range(4000):
        alt=''.join(rng.sample(s[:-1],len(s)-1))+s[-1]
        if canon(alt)!=canon(s):done.add(alt)
        if len(done)==499:break
    return sorted(done)

def inspect(p,source='proxi',partner=None):
    entries=list(csv.DictReader(open('forms.csv')))
    comps=json.loads((p/'competition.json').read_text())
    rows=[]
    sources=[]
    for j,(priority,key,scan,z,m,i,g,delta,status,assigned)in enumerate(select(p)):
        if priority>3:continue
        if source=='pair' and (priority not in (1,2) or (key[-1],scan) not in partner):continue
        spec=p/f'proxi/{key}_{scan}.json'
        if source=='proxi' and not spec.is_file():
            sources.append([j,priority,key[-1],g,i,status,'unavailable',0,'','',''])
            continue
        if source=='proxi':
            raw=spec.read_bytes()
            rec=json.loads(raw)[0]
            assert rec['usi']==f'mzspec:PXD027456:{key}:scan:{scan}'
            assert rec['status']=='READABLE'
            assert len(rec['mzs'])==len(rec['intensities'])>0
            meta={e['name']:e.get('value')for e in rec['attributes']}
            selected=float(meta['selected ion m/z'])
            recorded=int(meta.get('charge state') or 0)
            peaks=list(zip(rec['mzs'],rec['intensities']))
        else:
            selected,recorded,peaks=partner[key[-1],scan]
            raw=json.dumps([selected,recorded,peaks]).encode()
        diff=(selected-H)*z-m
        agree=int(recorded==z and min(abs(diff-jj*ISO)for jj in range(-2,3))<=.025*z)
        sources.append([j,priority,key[-1],g,i,status,'read',len(peaks),round(diff,5),agree,hashlib.sha256(raw).hexdigest()])
        e=entries[i]
        word=e['sequence'].replace('M','m') if int(e['oxidized']) else e['sequence']
        ac=int(e['acetylated'])
        ref={ (s,act,iso):acc for mass,s,act,iso,acc in comps.get(str(i),[]) if abs(m/(mass+iso*ISO)-1)<=5e-6}
        for top,high in [(50,2),(100,6)]:
            best=sorted(sorted(peaks,key=lambda t:-t[1])[:top])
            val,n,frac,passed,ions=fit(word,ac,best,z,high)
            tail=''
            if passed and g.startswith('A_'):
                decoys=shuffled(word)
                tail=round((1+sum(fit(x,ac,best,z,high)[0]>=val for x in decoys))/(len(decoys)+1),5)
            base=max(((fit(w,a,best,z,high),acc,w,a,iso)for (w,a,iso),acc in ref.items()),default=None)
            other=[round(base[0][0],5),base[0][1],round(base[0][2],5),base[0][3],*base[1:]]if base else ['']*8
            rows.append([j,top,key[-1],g,i,z,round(delta,3),status,assigned or '-',agree,n,len(word)-1,round(frac,5),round(val,5),passed,tail,len(ref),*other,ions])
    write(source+'_sources','index priority fraction target form status access peaks neutral_delta_Da agrees sha256',sources)
    write(source+'_scores','index top fraction target form charge ppm assignment peptide agrees breaks positions intensity score passes shuffle_tail alternatives alt_score alt_breaks alt_intensity alt_pass alt_accession alt_peptide alt_acetyl alt_isotope ions',rows)

if __name__=='__main__':
    inspect(Path(sys.argv[1]))
