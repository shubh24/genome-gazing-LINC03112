"""Reduce the E008 and E122 extracts to anonymous E125 counts. Do not save sequences from reads."""
from collections import Counter
from pathlib import Path
import csv, hashlib, itertools, json, sys

HERE = Path(__file__).resolve().parent
FULL = 'SRR9596299'
PREFIX = 19666465
RUNS = ['SRR11853162', 'SRR11853163', 'SRR9596297', FULL]
CODE = {''.join(c): a for c, a in zip(itertools.product('TCAG', repeat=3),
        'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG', strict=True)}

def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))

def save(dest, name, header, rows):
    with (dest / (name + '.csv')).open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)

def offsets(run, method):
    if method == 'E008':
        return {int(r['tag_position']): int(r['best_offset'])
                for r in read(HERE.parent/'pause/calibration.csv')
                if r['run'] == run and r['used'] == 'True'}
    assert method == 'refit' and run == FULL
    return {int(r['tag']): int(r['offset']) for r in read(HERE.parent/'arattarget/calibration.csv')
            if r['subset'] == 'full' and r['pass'] == '1'}

def summarize(work, prefixes, dest):
    dna = json.loads((work/'rn7.json').read_text())['dna'].upper()
    assert hashlib.sha256(dna.encode()).hexdigest() == 'eb2844959814a20187b24a94f77840cbd1f904898478b3fddc1f1ccab6b3fbdb'
    ref = dna[-249:]
    save(dest, 'reference', 'codon start0 chr20_first_1based triplet aa', [
        [i//3+1, i, 54423437+i, ref[60+i:63+i], CODE[ref[60+i:63+i]]] for i in range(0,129,3)])
    evidence, diagnostics, checksums = [], [], []
    def load(path, n=None):
        with path.open() as stream:
            x = list(itertools.islice(stream, n))
        checksums.append([path.name, len(x), hashlib.sha256(''.join(x).encode()).hexdigest()])
        return [s.split() for s in x]
    for run in RUNS:
        full = run == FULL
        subset = load(prefixes/(run+'.target'))
        legacy = load(work/'legacy.txt') if full else subset
        reads = {int(n): (s, int(y)-int(x)) for n,x,y,_,s in legacy}
        if full:
            assert [r for r in legacy if int(r[0]) <= PREFIX] == subset
            for n,s,_ in load(work/'candidate.txt'):
                assert reads.setdefault(int(n),(s,None))[0] == s
        maps = [{}, {}, {}]
        for n,(s,y) in sorted(reads.items()):
            tag = s.find('ATCGTA',27)
            assert len(s) == 52
            clean = s[3:tag-5] if tag != -1 else ''
            # Remove 3 bases at the left and 5 bases before the first adapter hit.
            # Require >=21 bases overlapping A. The start can lie outside the ORF.
            match = []
            if len(clean) >= 21 and set(clean) <= set('ACGT'):
                for p in range(21-len(clean),109):
                    region = ref[60+p:60+p+len(clean)]
                    err = sum(a != b for a,b in zip(clean,region,strict=True))
                    if err <= 1:
                        match.append((p,err))
            p1,e1 = match[0] if len(match) == 1 else (None, None)
            p0 = [p for p,e in match if e == 0]
            raw0 = p0[0]-3 if len(p0) == 1 else None
            raw1 = p1-3 if p1 is not None else None
            random = s[1:3]+s[tag-5:tag] if clean else ''
            groups = [lookup.setdefault(k,len(lookup)+1) for lookup,k in zip(maps,[s, clean, random],strict=True)]
            part = 'remaining' if full and n > PREFIX else 'prefix'
            evidence.append([run,n,part,tag,len(clean) or None,*groups,y,raw0,raw1])
        source = load(prefixes/(run+'.control'), 15000)
        control = load(work/'control.txt') if full else source
        if full:
            assert control[:15000] == source
        control = [(int(k),int(g),int(d),int(t),s) for k,g,d,t,s in control]
        assert all(t==s.find('ATCGTA',27) and len(s)==52 for _,_,_,t,s in control)
        for method in (['E008','refit'] if full else ['E008']):
            learned = set(control[:15000] if method=='E008' else control)
            off = offsets(run,method)
            accepted = {}
            for t in sorted({t for k,g,d,t,s in learned if k == 1}):
                start = Counter(-d for k,g,d,tag,s in learned if k==1 and tag==t)
                (x,a),(_,b) = (sorted(start.items(),key=lambda x:(-x[1], x[0]))+[(0,0)])[:2]
                if sum(start.values()) >= 150 and a >= 1.4*b and 11<=x<=20:
                    accepted[t] = x
                if t not in off:
                    continue
                # Stops are separate anchors. E008 offsets on 299 are also tested
                # on all available stop controls, as in E122.
                stop = [(g,s,d+x) for k,g,d,tag,s in control if k==2 and tag==t]
                for mode,data in [('raw',stop), ('read',set(stop)),
                                  ('insert',{(g,s[3:t-5],p) for g,s,p in stop})]:
                    h = Counter(p for _,_,p in data)
                    frames = [sum(h[p] for p in range(-27,-8) if p%3==j) for j in range(3)]
                    diagnostics.append([run, method, t, t-8, x, sum(start.values()), a,b,mode,
                                        *frames,*[h[p] for p in range(-12,7)]])
            assert accepted == off
    save(dest,'events','run record part tag length read_id insert_id tag7_id legacy exact one_mm',evidence)
    save(dest,'control','run rule tag length offset n_start top second mode f0 f1 f2 '+
         ' '.join('p'+str(i) for i in range(-12,7)),diagnostics)
    save(dest,'extracts','name used_lines sha256',checksums)

if __name__ == '__main__':
    summarize(Path(sys.argv[1]),Path(sys.argv[2]),HERE)
