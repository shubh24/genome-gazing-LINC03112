"""Broaden the timing check to all accepted scan assignments."""
from collections import defaultdict
import sys
from pathlib import Path
from timing import SETS,parse,write

def run(w):
    counts=defaultdict(list)
    extras=[]
    for g in SETS:
        unknown={(p.run,p.key) for p in parse(w,g) if not p.peptide}
        accepted=defaultdict(list)
        runs={}
        with (w/g).open() as f:
            next(f)
            for line in f:
                r=line.split('\t')
                key=(runs.setdefault(r[0],len(runs)+1),int(r[1]))
                if key not in unknown and (r[4]!='+' or r[5]=='+' or not r[6].strip()):continue
                z=int(r[10])
                if not 2<=z<=8:continue
                accepted[key[0],z].append((float(r[9]),key[1],float(r[12])*60,r[6].strip(),r[17].strip()))
        for (n,z),lst in accepted.items():
            lst.sort()
            for i,a in enumerate(lst):
                for j in range(i+1,len(lst)):
                    b=lst[j]
                    ppm=1e6*(b[0]/a[0]-1)
                    if ppm>10:break
                    if not (a[3] or b[3]):continue
                    dt=abs(a[2]-b[2])
                    if not a[3] or not b[3]:
                        x,y=(a,b) if not a[3] else (b,a)
                        extras.append((g,n,z,x[1],y[1],y[3],round(ppm,7),round(dt,6)))
                        continue
                    if a[3]==b[3] and a[4]!=b[4]:continue
                    for limit in [5,10]:
                        if ppm<=limit:
                            counts[g,limit,'same' if a[3]==b[3] else 'different'].append(dt)
    data=[]
    for limit in [5,10]:
        for g in [*SETS,'all']:
            for label in ['same','different']:
                lst=sum([v for (s,l,t),v in counts.items() if (g==s or g=='all') and limit==l and t==label],[])
                data.append([g,label,limit,len(lst),*[sum(t<=sec for t in lst) for sec in [1,5,15,30]]])
    write('controls','set sequences ppm pairs within1s within5s within15s within30s',data)
    write('extended','set run charge unassigned_scan assigned_scan sequence delta_ppm delta_s',extras)
    for ppm in [5,10]:
        print(ppm,[len({(r[0],r[1],r[3]) for r in extras if r[-2]<=ppm and r[-1]<=sec}) for sec in (1,5,15,30,4000)])
if __name__=='__main__':run(Path(sys.argv[1]))
