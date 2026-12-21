"""Match measured precursor masses in PXD027456. These are not identifications."""
import bisect
import json
import csv
import gzip
import hashlib
import math
import re
import sys
import zlib
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from pair import choose

A='MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI'
RES=dict(zip('ARNDCEQGHILKMFPSTWYV',[71.037113805,156.10111105,114.04292747,115.026943065,103.009184505+57.021463735,129.042593135,128.05857754,57.021463735,137.058911875,113.084063975,113.084063975,128.094963015,131.040484645,147.068413945,97.052763875,87.032028435,101.047678505,186.07931298,163.063328575,99.068413945]))
H=1.0072764666
W=18.01056468
OX=15.99491462
AC=42.01056468
ISO=1.00335484

def canon(s):
    return s.replace('I','L')

def write(name,header,rows):
    with open(name+'.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(header.split())
        out.writerows(rows)

def forms(p):
    ref={h.split('|')[1]:''.join(h.splitlines()[1:])for h in gzip.open(p/'ref.gz','rt').read().lstrip('>').split('\n>')}
    assert len(ref)==20414
    targets=[('A_start',A[:10]),('A_core',A[10:34]),('A_end',A[34:]),('A_start_core',A[:34]),('A_core_end',A[10:])]
    assert W+sum(RES[x] for x in A)>4600
    for acc,name in [('O14957','UQCR11'),('Q9P0U1','TOMM7'),('P04406','GAPDH'),('P00338','LDHA')]:
        for s in re.split('(?<=[KR])',ref[acc]):
            if 7<=len(s)<=24 and 'M' not in s and sum(canon(s) in canon(t) for t in ref.values())==1:
                targets.append((name,s))
    result=[]
    for group,seq in targets:
        mass=W+sum(RES[x] for x in seq)
        for ox in range(1+seq.count('M')):
            for ac in range(1+int(seq.startswith('MQSLI'))):
                measured=mass+ox*OX+ac*AC
                if measured<=4600:
                    result.append((measured,group,seq,ox,ac))
    return sorted(result)

def lines(p):
    inflater=zlib.decompressobj(-15)
    prev=b''
    digest=hashlib.sha256()
    crc=total=0
    for block in sorted(p.glob('block_*'),key=lambda t:int(t.name.split('_')[-1])):
        with block.open('rb') as f:
            while b:=f.read(1048576):
                part=inflater.decompress(b)
                digest.update(part)
                crc=zlib.crc32(part,crc)
                total+=len(part)
                rows=(prev+part).split(b'\n')
                prev=rows.pop()
                for row in rows:
                    yield row.split(b'\t')
    assert inflater.eof and not prev
    assert crc==404377822 and total==1264208572
    write('source','table sha256 bytes zip_crc32',[['msmsScans.txt',digest.hexdigest(),total,crc]])

def run(p):
    meta=ET.parse(p/'mq.xml')
    assert meta.findtext('.//fixedModifications/string')=='Carbamidomethyl (C)'
    assert meta.findtext('.//mainSearchTol')=='4.5' and meta.findtext('.//firstSearchTol')=='20'
    assert set(x.text for x in meta.findall('.//variableModifications/string'))=={'Oxidation (M)','Acetyl (Protein N-term)'}
    assert meta.findtext('.//enzymes/string')=='Trypsin/P'
    pair=choose(p)
    chosen={Path(r['fileName']).stem.encode() for r in pair}
    ff=forms(p)
    write('forms','form target sequence oxidized acetylated neutral_Da',[[i,g,s,o,a,round(m,7)]for i,(m,g,s,o,a)in enumerate(ff)])
    print(len(ff),'mass targets',flush=True)
    idx=sorted((m+extra*ISO,i,extra) for i,(m,g,s,o,a) in enumerate(ff) for extra in (0,1))
    entries=lines(p)
    cols=next(entries)
    raw,scan,mz,mass,z,ident,seq,mod,fragment,analyzer=[cols.index(x.encode())for x in ['Raw file','Scan number','m/z','Mass','Charge','Identified','Sequence','Modifications','Fragmentation','Mass analyzer']]
    samples=defaultdict(Counter)
    identities=defaultdict(hashlib.sha256)
    hits=defaultdict(list)
    for row in entries:
        runfile=row[raw]
        identities[runfile].update(b'|'.join([row[scan],row[z],row[ident],row[seq],row[mod]])+b'\n')
        c=samples[runfile]
        c['scans']+=1
        c['identified']+=int(row[ident]==b'+')
        charge=int(row[z])
        m=float(row[mass])
        if charge==0 or not math.isfinite(m):
            c['unusable']+=1
            continue
        assert abs((float(row[mz])-H)*charge-m)<0.0001
        c['valid']+=1
        if not (row[fragment]==b'HCD' and row[analyzer]==b'FTMS'):
            c['mode']+=1
        start=bisect.bisect_left(idx,(m/1.00002,))
        for j in range(start,len(idx)):
            model,i,isotope=idx[j]
            if model>m/.99998:break
            err=(m/model-1)*1e6
            g,s,o,a=ff[i][1:]
            observed=row[seq].strip().decode()
            annotation=row[mod].strip().decode()
            assert bool(observed)==(row[ident]==b'+')
            match=canon(observed)==canon(s) and ('Oxidation' in annotation)==bool(o) and ('Acetyl' in annotation)==bool(a)
            status='same' if match else ('other' if observed else 'unassigned')
            hits[runfile].append((int(row[scan]),charge,m,i,g,err,isotope,status,observed))
    repeated,=[k for k in samples if k.endswith(b' (1)')]
    assert identities[repeated].digest()==identities[repeated[:-4]].digest()
    tabulate(p,ff,chosen,samples,hits)
def tabulate(p,ff,chosen,samples,hits):
    files={Path(j['fileName']).stem.encode() for j in json.load(open(p/'files.json')) if j['fileName'].endswith('.raw')}
    labels={}
    aliases=[]
    for f in sorted(samples):
        if f.endswith(b' (1)'):
            aliases.append(f)
            continue
        k,=[g for g in files if f.endswith(g)]
        assert k not in labels.values()
        labels[f]=k
    alias,=aliases
    assert labels.keys()<=samples.keys() and len(labels)==len(files)==70
    assert samples[alias]==samples[alias[:-4]]
    assert len(hits[alias])==len(hits[alias[:-4]])
    for a,b in zip(hits[alias],hits[alias[:-4]]):
        assert all(a[i]==b[i] for i in (0,1,3,4,6,7,8))
        assert abs(a[2]/b[2]-1)<1e-6
    report=[]
    for f in ('all','1','2','3','4','5','6','7','pair3','pair7','repeat'):
        if f=='repeat':
            keys=[alias]
        else:
            keys=[name for name,k in labels.items() if f=='all' or k.decode()[-1]==f or (k in chosen and f=='pair'+k.decode()[-1])]
        assert len(keys)==(70 if f=='all' else 10 if f.isdigit() else 1)
        c=sum((samples[k] for k in keys), Counter())
        report.append([f,len(keys),*(c[j] for j in ['scans','identified','valid','unusable','mode'])])
    write('coverage','group files scans identified usable excluded other_mode',report)
    selected=defaultdict(list)
    for f,b in labels.items():
        key=b.decode()[-2:]
        assert len(key)==2
        selected[key]=hits[f]
    assert len(selected)==70
    ix=defaultdict(set)
    case=Counter()
    pilot={f.decode()[-2:]for f in chosen}
    bins=['all','1','2','3','4','5','6','7','pair3','pair7']
    samps=['full','full20','plus_isotope','study45']
    for key,rows in selected.items():
        for scan,charge,m,i,g,ppm,iso,status,observed in rows:
            for subset in (['plus_isotope'] if iso else ['full20']+(['full'] if abs(ppm)<=5 else [])+(['study45'] if abs(ppm)<=4.5 else [])):
                if subset=='plus_isotope' and abs(ppm)>5: continue
                for frac in ['all',key[-1]]+(['pair'+key[-1]] if key in pilot else []):
                    for group in [g]+(['A_all'] if g.startswith('A_') else []):
                        idx=(subset,frac,group)
                        ix[idx].add(key[0])
                        ix[idx+(status,)].add(key[0])
                        case[idx+(status,)]+=1
    groups=sorted({g for m,g,s,o,a in ff}|{'A_all'})
    rows=[]
    for sub in samps:
        for frac in bins:
            for group in groups:
                idx=(sub,frac,group)
                states=('same','other','unassigned')
                cnt=[case[idx+(j,)]for j in states]
                rows.append([*idx,sum(cnt),*cnt,len(ix[idx]),*[len(ix[idx+(j,)])for j in states]])
    write('precursors','screen fraction target mass_hits same other unassigned brains same_brains other_brains unassigned_brains',rows)
    tests=[]
    for group in groups:
        for status in ['any','same','unassigned']:
            q=() if status=='any' else (status,)
            x=ix[('full','3',group)+q]
            y=ix[('full','7',group)+q]
            tests.append([group,status,len(x-y),len(y-x),len(x&y),10-len(x|y)])
    write('paired','target status pellet_only soluble_only both neither',tests)
    stats=Counter((i,z,status,observed or '-')for key,items in selected.items()
        for scan,z,m,i,g,ppm,iso,status,observed in items if g.startswith('A_') and not iso and abs(ppm)<=5)
    write('alternatives','form charge status assigned_sequence scans',[[*k,n]for k,n in sorted(stats.items())])
    bins=Counter((i,key[-1],status) for key,items in selected.items() for scan,z,m,i,g,ppm,iso,status,observed in items if not iso and abs(ppm)<=5)
    write('by_form','form fraction same other unassigned',
          [[i,f,*[bins[i,f,t]for t in ('same','other','unassigned')]]for i in range(len(ff))for f in '1234567'])
    with (p/'run_hits.json').open('w') as out:
        json.dump({k.decode():hits[f]for f,k in labels.items()},out)

if __name__=='__main__':
    run(Path(sys.argv[1]))
