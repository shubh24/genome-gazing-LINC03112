"""E110. Element counts, precursor and b/y comparisons. Python 3.11+, standard library."""
import csv
from pathlib import Path
from collections import Counter

ROOT = Path(__file__).resolve().parent
ATOMS = 'CHNOS'
MASS = (12.0, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744)
PROTON = 1.0072764666
RES = {
    'A':(3,5,1,1,0), 'D':(4,5,1,3,0), 'E':(5,7,1,3,0), 'I':(6,11,1,1,0),
    'K':(6,12,2,1,0), 'L':(6,11,1,1,0), 'M':(5,9,1,1,1), 'N':(4,6,2,2,0),
    'P':(5,7,1,1,0), 'Q':(5,8,2,2,0), 'S':(3,5,1,2,0), 'T':(4,7,1,2,0),
    'V':(5,9,1,1,0), 'Y':(9,9,1,2,0),
}
WATER = (0,2,0,1,0)
AMMONIA = (0,3,1,0,0)
ACETYL = (2,2,0,1,0)
OXYGEN = (0,0,0,1,0)
MSO = (1,4,0,1,1)
SEQ = {'A':'MQSLISPVTK', 'actin':'EITALAPSTMK', 'other':'ELLAVPDNYK'}
COMP = ('A_AcOx','actin','other')
TOL = 20e-6

def atoms(s, ac=False, ox=False, water=True):
    blocks = [RES[a] for a in s]
    if ac: blocks.append(ACETYL)
    if ox and 'M' in s: blocks.append(OXYGEN)
    if water: blocks.append(WATER)
    return tuple(map(sum,zip(*blocks)))

def mass(v):
    return sum(x*y for x,y in zip(MASS,v))

def formula(v):
    return ''.join(x+(str(n) if n>1 else '') for x,n in zip(ATOMS,v) if n)

def mz(neutral,z):
    return neutral/z + PROTON

def variants():
    for name,s in SEQ.items():
        for ac,ox,suffix in [(0,0,''),(1,0,'_Ac'),(0,1,'_Ox'),(1,1,'_AcOx')]:
            if ox and 'M' not in s: continue
            yield name+suffix,s,ac,ox

def precursors():
    reference = mass(atoms(SEQ['A'],True,True))
    for name,s,ac,ox in variants():
        v = atoms(s,ac,ox)
        m = mass(v)
        yield [name,s,ac,ox,formula(v),f'{m:.9f}',f'{mz(m,1):.7f}',f'{mz(m,2):.7f}',
               f'{m-reference:.9f}',f'{1e6*(m/reference-1):.6f}',int(abs(m/reference-1)<=5e-6)]

def ions():
    for name,s,ac,ox in variants():
        if name not in COMP: continue
        for cut in range(1,len(s)):
            for series,part in [('b',s[:cut]),('y',s[cut:])]:
                m = mass(atoms(part,ac and series=='b',ox,series=='y'))
                losses = {'none':0.0,'H2O':mass(WATER),'NH3':mass(AMMONIA)}
                if ox and 'M' in part: losses['CH3SOH']=mass(MSO)
                for loss,delta in losses.items():
                    for z in (1,2):
                        yield name,cut,series+str(len(part)),part,z,loss,mz(m-delta,z)

def label(r):
    return f'{r[0]}:{r[2]}+{r[4]}' + ('' if r[5]=='none' else '-'+r[5])

def comparisons():
    rows = list(ions())
    for r in rows:
        if r[5] not in ('none','CH3SOH'): continue
        m = r[-1]
        candidates = [x for x in rows if x[0]!=r[0]]
        equal = [x for x in candidates if abs(x[-1]-m)<=m*TOL]
        overlap = [x for x in candidates if abs(x[-1]-m)<=(x[-1]+m)*TOL]
        ordinary = [x for x in equal if x[5]=='none']
        nearest = min((x for x in candidates if x[5]=='none'), key=lambda x:abs(x[-1]-m))
        yield [*r[:-1],f'{m:.7f}',label(nearest),f'{1e6*(nearest[-1]/m-1):.4f}',
               ' '.join(map(label,ordinary)),' '.join(map(label,equal)),' '.join(map(label,overlap))]

def counts(rows):
    for name in COMP:
        for loss in ('none','CH3SOH'):
            for z in (1,2):
                group = [x for x in rows if (x[0],x[4],x[5])==(name,z,loss)]
                if not group: continue
                free = [x for x in group if not x[-1]]
                yield [name,loss,z,len(group),sum(not x[-3] for x in group),
                       sum(not x[-2] for x in group),len(free),len({x[1] for x in free}),
                       ' '.join(x[2] for x in group if x[-1])]

def history():
    for study,source,key,form in [('PXD027456','afractions/alternatives','assigned_sequence','18'),
                                  ('PXD041543','aneuralfractions/choices','accepted_other_sequence','5')]:
        with (ROOT.parent/(source+'.csv')).open() as f:
            group = [x for x in csv.DictReader(f) if x['form']==form]
        counts = Counter()
        for x in group:
            counts[x[key] if x['status']=='other' else 'unassigned'] += int(x['scans'])
        yield [study,form,sum(counts.values()),counts[SEQ['actin']],counts[SEQ['other']],
               counts['unassigned'],sum(n for s,n in counts.items() if s not in (*SEQ.values(),'unassigned'))]

def tables():
    rows = list(comparisons())
    return {
        'precursors':('variant sequence acetylated Met_oxidized formula neutral_Da mz1 mz2 difference_Da difference_ppm within_5ppm',precursors()),
        'fragments':('variant cut ion sequence charge loss mz nearest_no_loss signed_ppm other_no_loss_20ppm other_with_losses_20ppm overlapping_windows_with_losses',rows),
        'counts':('variant loss charge predictions distinct_simple distinct_allow_losses disjoint_windows cuts_disjoint overlapping_ions',counts(rows)),
        'previous':('accession form all_scans actin ELLAVPDNYK unassigned other_assigned',history()),
    }

if __name__=='__main__':
    for name,(header,rows) in tables().items():
        with (ROOT/(name+'.csv')).open('w',newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(header.split())
            w.writerows(rows)
