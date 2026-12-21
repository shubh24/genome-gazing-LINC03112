"""E120. Compare the rat A prediction with the rat hippocampus workbook."""
import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / name) for name in ('atwins', 'aintact')]
from twins import mass, elements, canonical
from formula import MASS, mz
from review import score

BASE = 'https://massive.ucsd.edu/ProteoSAFe/dataset_files.jsp?task='
URLS = {
    'official.xlsx': 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41587-025-02669-x/MediaObjects/41587_2025_2669_MOESM3_ESM.xlsx',
    'm1': BASE + '1414496353314110b391a9356119ad5d',
    'm2': BASE + '3440b50ceb9940c28ed90d48393c2439',
}
SHA = '7e06067fe1dcf7993795e46f46e0e83ed16e070bbd89e25a96ac6c70c0c11350'
ISO = 1.00335484

def query():
    with (HERE.parent/'animalstarts'/'sequences.csv').open() as f:
        r, = [r for r in csv.DictReader(f) if r['assembly']=='rn7']
    assert (r['chr'],r['first'],r['last'],r['strand']) == ('chr20','54423437','54423565','+')
    assert r['prediction']=='MQPLVSPVTKALLVALFVFAILLILYVILWYICRDADCDHGL*'
    assert r['matching_residues']=='36'
    return r['prediction'][:-1]

def table(name, fields, data):
    with (HERE/(name+'.csv')).open('w',newline='') as out:
        writer = csv.writer(out,lineterminator='\n')
        writer.writerow(fields.split())
        writer.writerows(data)

def files(folder):
    result, sources = [], []
    for name,url in URLS.items():
        path=folder/name
        if name=='official.xlsx':
            with path.open('rb') as stream:
                d=hashlib.file_digest(stream,'sha256').hexdigest()
            assert d==SHA
            sources.append([name,url,'file',path.stat().st_size,d])
            continue
        # The repository pages include changing use dates. Hash the stable inventory.
        obj=json.loads(re.search(r'var dataset_files = (.+);',path.read_text())[1])
        rows=obj['row_data']
        assert len(rows)==obj['total_rows']
        acc={'m1':'MSV000096472','m2':'MSV000092360'}[name]
        assert all(x['file_descriptor'].startswith('f.'+acc+'/') for x in rows)
        stable=sorted((x['name'],x['size']) for x in rows)
        key=json.dumps(stable,separators=(',',':')).encode()
        sources.append([acc,url,'sorted_name_size_pairs',len(key),hashlib.sha256(key).hexdigest()])
        sizes=defaultdict(list)
        for x,n in stable:
            sizes[x.rsplit('.',1)[1].lower()].append(n)
        for ext,nn in sorted(sizes.items()):
            result.append([acc,ext,len(nn),sum(nn),min(nn),max(nn)])
    table('sources','source url hash_input hashed_bytes sha256',sources)
    table('inventory','source extension files total_bytes min_bytes max_bytes',result)

def read_book(path):
    with ZipFile(path) as z:
        ss=[''.join(t.text or '' for t in x.findall('.//{*}t'))
            for x in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        names=[e.get('name') for e in ET.fromstring(z.read('xl/workbook.xml')).findall('.//{*}sheet')]
        def rows(name,limit=None):
            out=[]
            with z.open('xl/worksheets/sheet%d.xml'%(names.index(name)+1)) as f:
                for _,row in ET.iterparse(f,events=['end']):
                    if not row.tag.endswith('}row'):
                        continue
                    result={}
                    for c in row.findall('{*}c'):
                        val=c.findtext('{*}v')
                        if val:
                            result[c.attrib['r'].rstrip('0123456789')]=ss[int(val)] if c.get('t')=='s' else val
                    out.append(result)
                    row.clear()
                    if limit and len(out)==limit:
                        break
            return out
        features=[float(r['A']) for r in rows('Data 3.1')[2:]]
        assert len(set(features))==len(features)==566
        for sheet in ('Data 3.2','Data 3.3'):
            header=rows(sheet,2)[1]
            assert [float(x.split(':')[1]) for x in header.values() if x.startswith('Mass:')]==features
        tagged=rows('Data 5.4')[2:]
        ids={r['A'] for r in tagged}
        assert len(ids)==len(tagged)==165
        for sheet,n,skip in [('Data 2.1',7,5),('Data 3.4',2,3)]:
            header=rows(sheet,n)[n-1]
            labels=list(header.values())[skip:]
            assert len(labels)==165 and {x.removeprefix('tv|').removesuffix(' Score') for x in labels}==ids
        tissue=[float(r['D'].split()[0]) for r in rows('Data 4')[3:] if 'C' in r]
        assert len(tissue)==23
        lib=[r['A'] for r in rows('Data 5.3') if r and not r['A'].startswith('Data 5.3.')]
        assert len(lib)==2*7054
        seqs=defaultdict(set)
        for h,s in zip(lib[::2],lib[1::2]):
            assert h.startswith('>') and re.fullmatch('[A-Z]+',s)
            seqs[h.split('|')[1]].add(s)
        return features,tagged,tissue,seqs

def forms(a):
    for rm,ac,ox,link in product(range(2),repeat=4):
        if rm and ox:
            continue
        m=mass(elements(a[rm:],False,ac,ox))-2*link*MASS[1]
        allowed=[z for z in range(1,21) if 500<=mz(m,z)<=1500]
        yield (rm,ac,ox,link,m,min(allowed),max(allowed))

def near(masses,t,shift=0):
    return min((abs((m-t-s*ISO)*1e6/t),m,s) for m in masses for s in range(-shift,shift+1))

def compare(features,tagged,tissue,seqs):
    a=query()
    ref=[float(r['C']) for r in tagged]
    pools={'features':features,'tissue':tissue,'theory':ref}
    table('mass_ranges','group count min_Da max_Da below4000 from4000_to_below5000',
          [[k,len(v),min(v),max(v),sum(x<4000 for x in v),sum(4000<=x<5000 for x in v)] for k,v in pools.items()])
    masses=[]
    for rm,ac,ox,link,t,low,high in forms(a):
        for name,pool in pools.items():
            ppm,closest,_=near(pool,t)
            err,best,steps=near(pool,t,2)
            masses.append([name,rm,ac,ox,link,round(t,7),low,high,round(closest,3),round(ppm,5),round(best,3),steps,round(err,5)])
    table('mass','comparison remove_M acetyl oxidized disulfide prediction_Da low_charge high_charge closest_Da abs_ppm closest_shifted_Da isotope_steps shifted_abs_ppm',masses)
    table('controls','group targets allowed_isotope_steps within_3ppm within_10ppm',
          [[g,len(pool),n,*[sum(near(features,x,n)[0]<=tol for x in pool) for tol in [3,10]]]
          for g,pool in [('theory',ref),('tissue',tissue)] for n in [0,1,2]])
    seqset=set().union(*seqs.values())
    accepted=set()
    matches=Counter()
    mismatches=[]
    for row in tagged:
        k,*suffix=row['A'].split('_')
        ac='MOD:00394' in suffix
        assert ac==bool(row.get('B'))
        exp=float(row['C'])
        candidate=[]
        for orig in seqs[k]:
            if '-M' in suffix and not orig.startswith('M'):
                continue
            s=orig[int('-M' in suffix):]
            pred=mass(elements(s,False,int(ac)))
            candidate.append((abs(pred-exp),s))
        err,s=min(candidate)
        if err<=.0051:
            matches[ac]+=1
            accepted.add(s)
        else:
            mismatches.append([row['A'],exp,round(err,6)])
    table('discrepancies','identifier target_Da min_absolute_difference_Da',mismatches)
    table('calculation','acetyl rows checked discrepancy',
          [[int(ac),n,matches[ac],n-matches[ac]] for ac,n in sorted(Counter(bool(r.get('B')) for r in tagged).items())])
    summary=[]
    for name,pool in [('A',{a}),('library',seqset),('matched_unique_chains',accepted)]:
        ref8={a[k:k+8] for k in range(35)}
        il8={canonical(m) for m in ref8}
        kd=[score(s) for s in pool if len(s)>=19 and 'U' not in s]
        summary.append([name,len(pool),min(map(len,pool)),max(map(len,pool)),
                        sum(len(s)==42 for s in pool),sum(a in s for s in pool),
                        sum(canonical(a) in canonical(s) for s in pool),
                        sum(any(m in s for m in ref8) for s in pool),
                        sum(any(m in canonical(s) for m in il8) for s in pool),
                        len(kd),sum(k>=score(a) for k in kd),round(max(kd)/190,5)])
    table('chains','group unique min_length max_length length42 full full_IL any8 any8_IL eligible_KD at_least_A_KD max_mean_KD',summary)
    print('Library entries 7054. Distinct accession labels',len(seqs))
    print(summary)
    print(matches,mismatches)

if __name__=='__main__':
    root=Path(sys.argv[1])
    files(root)
    compare(*read_book(root/'official.xlsx'))
