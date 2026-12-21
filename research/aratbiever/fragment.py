"""Check fragment evidence for rat A and the assigned sequences in the ion-trap records."""
import hashlib,json,math,random,sys
from bisect import bisect_left
from pathlib import Path
from screen import table,forms,read,H,ISO,canon
from survey import AA,AC,W
from retrieve import usi,decode

def match(s,acetyl,peaks,z,tol):
    entire=W+acetyl*AC+sum(AA[c] for c in s)
    b=AC*acetyl
    marked=set()
    cuts=set()
    names=[]
    for j,x in enumerate(s[:-1],1):
        b+=AA[x]
        for kind,mass in [('b',b),('y',entire-b)]:
            for q in range(1,min(z,3)):
                target=H+mass/q
                start=bisect_left(peaks,(target-tol,))
                end=bisect_left(peaks,(target+tol,math.inf))
                eligible=[i for i in range(start,end) if i not in marked]
                if not eligible:continue
                idx=min(eligible,key=lambda i:abs(peaks[i][0]-target))
                marked.add(idx);cuts.add(j)
                names.append(kind+str(j if kind=='b' else len(s)-j)+'+'+str(q))
    frac=sum(peaks[i][1] for i in marked)/sum(y for x,y in peaks)
    score=frac+len(cuts)/(len(s)-1)
    passed=int(len(cuts)>=max(5,math.ceil(.6*(len(s)-1))) and frac>=.15)
    both=int(any(x.startswith('b') for x in names) and any(x.startswith('y') for x in names))
    return score,len(cuts),frac,passed,both,' '.join(names)

def orders(seq):
    rng=random.Random('E124:'+seq)
    trials=set()
    pool=[]
    for _ in range(50000):
        middle=''.join(rng.sample(seq[1:-1],len(seq)-2))
        new=seq[0]+middle+seq[-1]
        key=canon(new)
        if key!=canon(seq) and key not in trials:
            trials.add(key); pool.append(new)
        if len(pool)==499:break
    return pool

def check(root):
    jobs=json.loads((root/'jobs.json').read_text())
    scores=[]
    spectra=[]
    models=forms()
    for i,r in enumerate(jobs):
        f=root/f'spectrum_{i}.json'
        if not f.exists(): continue
        data=f.read_bytes(); obj=decode(data,usi(r))
        attrs={v['name']:v.get('value') for v in obj['attributes']}
        assert int(attrs['ms level'])==2
        z=r['z']; observed=float(attrs['selected ion m/z']); rec=int(attrs.get('charge state') or 0)
        delta=observed-r['mz']
        rt=float(attrs['scan start time'])-60*r['rt']
        peaks=sorted(((m,v) for m,v in zip(obj['mzs'],obj['intensities']) if m>0 and v>0 and math.isfinite(m+v)),key=lambda t:-t[1])
        ok=int(z==rec and abs(delta)<=.025)
        spectra.append((i,r['n'],r['role'],z,rec,round(delta,7),round(rt,5),ok,len(peaks),attrs.get('filter string','').split('@')[-1].split(' ')[0],hashlib.sha256(data).hexdigest()))
        candidates=[]
        s=r['seq']
        if 'Oxidation' in r['mod']:
            assert s.count('M')==1
            s=s.replace('M','m')
        candidates.append(('assigned',s,int('Acetyl' in r['mod'])))
        if r['role']=='A':
            _,t,ox,ac,m=models[r['form']]
            candidates.append(('A',t,ac))
        for top,tol in [(50,.5),(100,.5),(50,.25)]:
            selected=sorted(peaks[:top])
            for role,word,ac in candidates:
                expected=W+ac*AC+sum(AA[x]for x in word)
                observed_mass=(observed-H)*z
                k=min(range(-2,3),key=lambda n:abs(observed_mass-n*ISO-expected))
                ppm=(observed_mass-k*ISO-expected)*1e6/expected
                score,n,frac,passed,both,ions=match(word,ac,selected,z,tol)
                if role=='assigned':comp_score=score
                beats=total=flag=''
                if role=='A' and top==50 and tol==.5:
                    trials=orders(word)
                    total=len(trials)
                    beats=sum(match(seq,ac,selected,z,tol)[0]>=score for seq in trials)
                    flag=int(ok and abs(ppm)<=5 and passed and both and score>comp_score and beats==0 and total==499)
                scores.append((i,r['role'],role,top,tol,word.upper(),ac,int('m' in word),k,round(ppm,5),n,len(word)-1,round(frac,7),round(score,7),passed,both,total,beats,flag,ions))
    table('spectra','index run target charge recorded_charge offset_Th rt_delta_s agrees peaks fragmentation sha256',spectra)
    table('scores','index target model top tolerance_Da sequence acetyl ox isotope_step measured_ppm breaks possible intensity score pass both trials at_least_score flag ions',scores)
    output=[]
    for top,tol in [('50','0.5'),('100','0.5'),('50','0.25')]:
        for test,label in [('controls','assigned'),('A','assigned'),('A','A')]:
            rs=[r for r in read('scores') if (r['target']=='A')==(test=='A') and r['model']==label and r['top']==top and r['tolerance_Da']==tol]
            output.append([top,tol,test,label,len(rs),sum(int(r['pass'])for r in rs),sum(int(r['pass'])*int(r['both'])for r in rs),max((int(r['breaks'])for r in rs),default=''),sum(int(r['flag'] or 0)for r in rs)if label=='A' and top=='50' and tol=='0.5' else ''])
    table('summary','top tolerance_Da target model records passed passed_both max_breaks flags',output)
    print(output[:3])
if __name__=='__main__':check(Path(sys.argv[1]))
