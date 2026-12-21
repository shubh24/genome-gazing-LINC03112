"""Read the published fitted Table S2. Work with DNA in transcript order."""
import csv
import hashlib
from collections import Counter
from pathlib import Path
from statistics import correlation, median
from xml.etree import ElementTree as ET
from zipfile import ZipFile

DIGEST={
    'msb0010-0748-SD3.txt':'8454e92fab485327af1d53a7bbbe6d088ae00197f001987e58cfea58114e2d9a',
    'msb0010-0748-SD8.xlsx':'0c2f8737054bc7a9958989e388ddd42810139bcaa465a27c8b01776bf46558cc'
}


def input_file(root,name):
    p=Path(root)/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==DIGEST[name]
    return p


def table(root):
    """Return a dictionary from 11 DNA letters to score, lower, upper and midrank percentile."""
    f=input_file(root,'msb0010-0748-SD3.txt')
    with f.open() as handle:
        assert 'dinucleotide PWM' in next(handle)
        rows=csv.reader(handle,delimiter='\t')
        assert next(rows)==['sequence','efficiency','lower.bound','upper.bound']
        values={}
        for mol,point,low,high in rows:
            key=mol.replace('U','T')
            assert len(key)==11 and key[6:9]=='ATG' and set(key)<=set('ACGT')
            assert key not in values and 0<int(low)<=int(point)<=int(high)
            values[key]=int(point),int(low),int(high)
    assert len(values)==65536
    counts=Counter(x[0] for x in values.values())
    ranks={}
    prior=0
    for point,n in sorted(counts.items()):
        ranks[point]=round((prior+n/2)*100/len(values),3)
        prior+=n
    return {s:(p,l,h,ranks[p]) for s,(p,l,h) in values.items()}


def figure4(root):
    """Read only the 79 source rows of Figure 4 to validate transfer and scale."""
    p=input_file(root,'msb0010-0748-SD8.xlsx')
    with ZipFile(p) as z:
        strings=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('{*}si')]
        sheet=ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
        rows=[]
        for row in sheet.findall('{*}sheetData/{*}row'):
            data={}
            for c in row.findall('{*}c'):
                v=c.findtext('{*}v')
                if v is not None:
                    data[c.get('r')[0]]=strings[int(v)] if c.get('t')=='s' else float(v)
            if data:
                rows.append(data)
    assert rows[1]['A']=='TIS Sequence' and 'Flow Cytometry' in rows[1]['B'] and rows[1]['E']=='Dinucleotide PWM'
    direct={r['A'].replace('U','T'):r for r in rows[2:]}
    assert len(direct)==len(rows)-2==79
    return direct


def features(seq):
    assert len(seq)==11 and seq[6:9]=='ATG'
    return int(seq[3] in 'AG')+int(seq[9]=='G')


def write(name,columns,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


def controls(model,direct):
    observations={s:round(r['B']*100) for s,r in direct.items()}
    fit4={s:round(r['E']*100) for s,r in direct.items()}
    fit2={s:r[0] for s,r in model.items()}
    def r2(x,y):
        return round(correlation([x[s] for s in direct],[y[s] for s in direct])**2,5)
    assert round(r2(fit4,observations),2)==0.83
    assert observations['GCCACCATGGG']==100 and fit2['GCCACCATGGG']==83
    assert (min(fit2.values()),max(fit2.values()))==(12,150)
    write('validation','comparison n squared_correlation median_absolute_difference',[
        [name,len(direct),r2(x,y),median(abs(x[s]-y[s]) for s in direct)]
        for name,x,y in [('Fig4_model_vs_observed',fit4,observations),('Table_S2_vs_observed',fit2,observations),
                         ('Table_S2_vs_Fig4_model',fit2,fit4)]])
    by_feature=[]
    for name,source in [('Table_S2',fit2),('Fig4_observed',observations)]:
        for m3,p4 in [(0,0),(0,1),(1,0),(1,1)]:
            xs=[v for s,v in source.items() if (s[3] in 'AG')==m3 and (s[9]=='G')==p4]
            by_feature.append([name,m3,p4,len(xs),min(xs),median(xs),max(xs)])
    write('groups','dataset purine_minus3 G_plus4 n minimum median maximum',by_feature)
