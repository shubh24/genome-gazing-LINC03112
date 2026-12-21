"""E115. Compare theoretical human protein starts with peptides from other proteins."""
import csv
import gzip
import hashlib
import re
import sys
from bisect import bisect_left, bisect_right
from collections import defaultdict, Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent/'aformula'))
from formula import RES as OLD, WATER, ACETYL, OXYGEN, SEQ, formula, mass

RES = {**OLD, 'R':(6,12,4,1,0), 'C':(3,5,1,1,1), 'F':(9,9,1,1,0),
       'G':(2,3,1,1,0), 'H':(6,7,3,1,0), 'W':(11,10,2,1,0)}
CAM = (2,3,1,1,0)
SOURCE = '97e06262e2679f9541d1b10245f480f1cd82e00a79e2c99db032e6669dd5b48d'
A = SEQ['A']
CHANGES = {'A':(0,0), 'A_Ox':(0,1), 'A_Ac':(1,0), 'A_AcOx':(1,1),
           'actin':(0,0), 'other':(0,0)}

def canonical(s):
    return s.replace('I','L')

def elements(s, cam, ac=0, ox=0):
    v = [WATER]+[RES[c] for c in s]
    if ac: v.append(ACETYL)
    if ox: v.append(OXYGEN)
    if cam: v.extend([CAM]*s.count('C'))
    return tuple(map(sum,zip(*v)))

def starts(ref):
    d = defaultdict(set)
    for acc,s in ref.items():
        p = re.match('M[^KR]{7,9}[KR]',s)
        if p and set(p[0])<=RES.keys():
            d[p[0]].add(acc)
    return d

def digest(ref,study):
    # Number of missed cuts is the number of boundaries skipped after each start.
    for acc,s in ref.items():
        cuts = [0]+[m.end() for m in re.finditer('[KR]',s)]
        if cuts[-1]!=len(s): cuts.append(len(s))
        for i,begin in enumerate(cuts[:-1]):
            for skip,end in enumerate(cuts[i+1:i+(4 if study else 2)]):
                yield acc,begin+1,s[begin:end],skip

def panel(reference):
    result = []
    for name,(ac,ox) in CHANGES.items():
        s = SEQ.get(name,A)
        excluded = {acc for acc,protein in reference.items() if canonical(s) in canonical(protein)}
        result.append((name,s,ac,ox,excluded))
    return result

def search(ref,queries,study):
    form = {name:elements(s,study,ac,ox) for name,s,ac,ox,_ in queries}
    ordered = sorted((mass(form[name]),name,s,src) for name,s,_,_,src in queries)
    weights = [x[0] for x in ordered]
    hits = defaultdict(list)
    cases = []
    seen = set()
    library = Counter()
    low,high = min(weights)*.999995,max(weights)*1.000005
    resmass = {aa:mass(atoms)+(mass(CAM) if study and aa=='C' else 0) for aa,atoms in RES.items()}
    water = mass(WATER)
    for acc,pos,s,skip in digest(ref,study):
        library['total']+=1
        if len(s)<7:
            library['short']+=1
            continue
        try:
            m = sum(map(resmass.__getitem__,s))+water
        except KeyError:
            library['nonstandard']+=1
            continue
        if m>4600:
            library['heavy']+=1
            continue
        library['kept']+=1
        seen.add(s)
        if m<low or m>high: continue
        lo = bisect_left(weights,m/1.000005-1e-8)
        hi = bisect_right(weights,m/.999995+1e-8)
        if hi==lo: continue
        v = elements(s,study)
        for base,name,target,excluded in ordered[lo:hi]:
            ppm = (mass(v)/base-1)*1e6
            if abs(ppm)>5: continue
            exact = v==form[name]
            keep = acc not in excluded and canonical(s)!=canonical(target)
            if name in CHANGES:
                cases.append([name,s,formula(v),acc,pos,skip,int(exact),f'{ppm:.6f}',int(keep)])
            if keep: hits[name].append((s,acc,exact))
    library['distinct']=len(seen)
    return form,hits,cases,library

def summary(queries,form,hits):
    for name,s,_,_,src in queries:
        candidates = hits[name]
        row = [name,s,len(s),len(src),formula(form[name]),f'{mass(form[name]):.7f}']
        for subset in [[x for x in candidates if x[2]],candidates]:
            words = {x[0] for x in subset}
            row.extend([len(words),len({canonical(t) for t in words}),len({x[1] for x in subset}),len(subset)])
        example = min([x[0] for x in candidates if x[2]],default='')
        yield row+[example]

def aggregate(rows):
    from_start = [r for r in rows if r[0] not in CHANGES and r[1][1]!='M']
    m = mass(elements(A,False,1,1))
    primary = [r for r in from_start if r[2]==10]
    close = [r for r in primary if r[1].count('M')==1 and 'C' not in r[1]]
    groups = {'length10':primary,
              'one_M_no_C':close,
              'one_M_no_C_MQ':[r for r in close if r[1][1]=='Q'],
              'within_5_percent':[r for r in primary if abs(float(r[5])/m-1)<=.05],
              'length9_to_11':from_start,
              'allow_MM_length10':[r for r in rows if r[0] not in CHANGES and r[2]==10]}
    for label,items in groups.items():
        for unit in ['sequence','formula','I_or_L']:
            key = lambda r: r[4] if unit=='formula' else (canonical(r[1]) if unit=='I_or_L' else r[1])
            n = {key(r) for r in items}
            exact = {key(r) for r in items if r[6]}
            near = {key(r) for r in items if r[10]}
            one = {key(r) for r in items if r[6]==1}
            many = {key(r) for r in items if r[6]>1}
            yield [label,unit,sum(r[3] for r in items),len(n),len(exact),len(one-many),len(many),
                   len(near),len(near-exact),len(n-near)]

def write(name,header,rows):
    with (ROOT/(name+'.csv')).open('w',newline='') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow(header.split())
        out.writerows(rows)

def main(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SOURCE
    ref = {x.split('|')[1]:''.join(x.splitlines()[1:]) for x in gzip.open(path,'rt').read().lstrip('>').split('\n>')}
    assert len(ref)==20414
    start = starts(ref)
    queries = panel(ref)+[(s,s,1,1,start[s]) for s in sorted(start)]
    result,counts,controls,libraries,allcases = [],[],[],[],[]
    for condition in ('plain','study'):
        form,hits,cases,library = search(ref,queries,condition=='study')
        rows = list(summary(queries,form,hits))
        result.extend([[condition]+r for r in rows if r[0] not in CHANGES])
        controls.extend([[condition]+r for r in rows if r[0] in CHANGES])
        allcases.extend([[condition]+r for r in cases])
        counts.extend([[condition]+r for r in aggregate(rows)])
        libraries.append([condition,len(ref)]+[library[k] for k in 'total short nonstandard heavy kept distinct'.split()])
    header = ('condition target sequence length excluded_proteins formula neutral_Da exact_sequences exact_canonical '
              'exact_proteins exact_sites within5_sequences within5_canonical within5_proteins within5_sites exact_example')
    write('starts',header,result)
    write('controls',header,controls)
    write('counts','condition group unit proteins total any_exact one_exact multiple_exact within5 near_only none',counts)
    write('library','condition proteins sites short nonstandard heavy kept_sites distinct_sequences',libraries)
    write('candidates','condition target sequence formula accession start missed exact ppm eligible',allcases)

if __name__=='__main__': main(Path(sys.argv[1]))
