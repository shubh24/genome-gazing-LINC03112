"""Compare DNA from -10 through +7, with ATG at +1 through +3."""
from lookup import names, work
from retrieve import windows
from pathlib import Path
import json, csv
import re, hashlib
from itertools import product
code = dict(zip(map(''.join, product('TCAG', repeat=3)), 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))

def translate(s):
    return ''.join((code.get(s[i:i + 3], '?') for i in range(0, len(s) - 2, 3)))

def rc(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
target = 'MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI'

def digest(s):
    return hashlib.sha256(s.encode()).hexdigest()

def search(s, left):
    for strand, x in [('+', s), ('-', rc(s))]:
        for match in re.finditer('ATG', x):
            i = match.start()
            if i < 116 or x[i + 126:i + 129] not in ['TAG', 'TGA', 'TAA']:
                continue
            aa = translate(x[i:i + 126])
            n = sum((m == k for m, k in zip(aa, target)))
            if n < 32 or '*' in aa or '?' in aa:
                continue
            pos = left + (i if strand == '+' else len(x) - 1 - i) + 1
            yield (pos, strand, n, x[i - 116:i + 129])

def write(name, fields, rows):
    with open(name + '.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)
rows = []
sources = []
for sp, db, ch, left, right, orient, src in windows():
    path = work / (sp + '.sequence')
    if src == 'local':
        path = Path('../mouse/window.txt')
    if not path.exists():
        sources.append([sp, db, ch, left, right, orient, src, 'no_sequence', ''])
        continue
    s = path.read_text().upper().strip()
    assert len(s) == right - left
    hits = list(search(s, left))
    sources.append([sp, db, ch, left, right, orient, src, len(hits), digest(s)])
    if len(hits) != 1:
        continue
    pos, strand, n, x = hits[0]
    assert len(x) == 245
    if set(x) - set('ACGT'):
        raise ValueError('Ambiguous 245-base interval in ' + sp)
    if sp in ('hg38', 'rn7', 'mouse'):
        i = pos - left - 1 if strand == '+' else right - pos
        oriented = s if strand == '+' else rc(s)
        prev = next((r for r in csv.DictReader(open('../animalstarts/sequences.csv')) if r['assembly'] == db))
        assert digest(oriented[i - 457:i + 129]) == prev['context_sha256']
    # A starts at index 116. B starts at 10. A codon 38 starts at 227.
    a = x[106:123]
    b = x[:17]
    canonical = b[10:13] == 'ATG'
    stop = translate(x[10:]).find('*') if canonical else -1

    def markers(t):
        return t[7] + t[13]
    rows.append([
        sp, db, ch, pos, strand, orient, n,
        a, markers(a), b, b[10:13], markers(b) if canonical else '',
        3 * stop - 106 if stop >= 0 else '', x[227:230], x[229:232], digest(x),
        translate(x[116:242]), x[242:], ('stop' if stop >= 0 else 'none_through_A') if canonical else 'no_ATG'])
write('sites', 'source assembly chromosome A_base1 strand expected A_matches A_17 A_key at_minus106_17 triplet B_key B_first_stop A38 overlap113 sha256 A_peptide A_stop B_scan', rows)
write('windows', 'source assembly chromosome start0 end strand resource hits dna_sha256', sources)
write('lookups', 'species accession assembly status', [[sp, r.get('id', ''), r.get('assembly_name', ''), r.get('error', 'ok')] for sp in names for r in [json.loads((work / (sp + '.ens.json')).read_text())]])
