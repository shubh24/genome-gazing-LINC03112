"""Compare times in the 317 slice measurements from E119."""
from dataclasses import dataclass
import csv
import hashlib
from pathlib import Path
import sys
import math

ROOT=Path(__file__).resolve().parent
PREV=ROOT.parent/'aratpieces'
SETS=('MQ_NM','MQ_MP')

def read(path):
    with path.open() as f:return list(csv.DictReader(f))

def write(name,cols,values):
    with (ROOT/(name+'.csv')).open('w',newline='') as f:
        c=csv.writer(f,lineterminator='\n')
        c.writerow(cols.split())
        c.writerows(values)

@dataclass
class Entry:
    group:str
    run:int
    key:int
    form:int
    z:int
    mass:float
    rt:float
    width:float
    ids:tuple
    peptide:str
    mod:str
    mz:float
    score:float

def parse(w,group):
    expected=next(x for x in read(PREV/'sources.csv') if x['file']==group+'_accumulatedMsmsScans.txt')
    path=w/group
    with path.open('rb') as raw:
        assert hashlib.file_digest(raw,'sha256').hexdigest()==expected['sha256']
    matches={(int(r['run']),int(r['index'])):r for r in read(PREV/'slice_masses.csv') if r['source']==group}
    runs={}; rows=[]
    with path.open() as f:
        loc={k:j for j,k in enumerate(next(f).rstrip('\n').split('\t'))}
        for line in f:
            fields=line.split('\t')
            key=(runs.setdefault(fields[0],len(runs)+1),int(fields[1]))
            if key not in matches:continue
            r=matches.pop(key)
            def get(name):return fields[loc[name]].strip()
            assert abs(float(get('Mass'))-float(r['mass_Da']))<1e-6
            assert int(get('Charge'))==int(r['z'])
            assert get('Sequence')==r['suggestion']
            assert (get('Identified')=='+')==(r['status']=='assigned')
            vals=Entry(group,*key,int(r['form']),int(get('Charge')),float(get('Mass')),60*float(get('Precursor retention time')),60*float(get('Precursor retention length')),tuple(int(v) for v in get('PASEF precursor IDs').split(';') if v),get('Sequence'),get('Modifications'),float(get('m/z')),float(get('Score')))
            assert math.isfinite(vals.rt) and 0<vals.rt<4000 and vals.ids
            rows.append(vals)
    assert len(runs)==16 and not matches
    return rows

def nearest(point,records,criterion,ppm):
    candidates=[s for s in records if s is not point and s.group==point.group and point.run==s.run and point.form==s.form and point.z==s.z and abs(1-s.mass/point.mass)*1e6<=ppm and criterion(s)]
    if not candidates:return (0,None,None,None,None)
    chosen=min(candidates,key=lambda r:(abs(point.rt-r.rt),r.key))
    return len(candidates),chosen.key,abs(point.rt-chosen.rt),1e6*abs(chosen.mass/point.mass-1),len(set(point.ids).intersection(chosen.ids))

def run(w):
    rows=sum([parse(w,s) for s in SETS],[])
    details=[];summary=[]
    for p in rows:
        details.append([p.group,p.run,p.key,p.form,p.z,round(p.mass,7),round(p.rt,6),round(p.width,6),len(p.ids),p.peptide])
    write('times','set run scan form z mass_Da time_s width_s precursor_count assigned',details)
    pairs=[]
    for ppm in (5,10):
        for label in ['unknown_assigned','unknown_unknown','same_known','different_known']:
            def match(p,s):
                return {'unknown_assigned':bool(s.peptide),'unknown_unknown':not s.peptide,'same_known':s.peptide==p.peptide and s.mod==p.mod,'different_known':bool(s.peptide) and s.peptide!=p.peptide}[label]
            selected=[]
            for p in rows:
                if label.startswith('unknown')==bool(p.peptide):continue
                a=nearest(p,rows,lambda s:match(p,s),ppm)
                selected.append((p,a))
                pairs.append([p.group,p.run,p.key,ppm,label,*[round(x,6) if isinstance(x,float) else x for x in a]])
            for sub in (*SETS,'all','single','multiple'):
                subset=[(p,a) for p,a in selected if sub in ('all',p.group,'single' if len(p.ids)==1 else 'multiple')]
                for sec in (1,5,15,30):
                    nearby=[(p,a) for p,a in subset if a[2] is not None and a[2]<=sec]
                    distinct={(p.group,p.run,min(p.key,a[1]),max(p.key,a[1])) for p,a in nearby}
                    summary.append([sub,label,ppm,sec,len(subset),sum(a[0]>0 for p,a in subset),len(nearby),len(distinct),sum(a[4]>0 for p,a in nearby),len({(p.group,p.run)for p,a in nearby})])
    write('nearest','set run scan ppm comparison possible nearest_scan delta_s delta_ppm shared_identifiers',pairs)
    write('counts','set comparison ppm seconds scans eligible close distinct_pairs shared_identifiers runs',summary)
if __name__=='__main__':run(Path(sys.argv[1]))
