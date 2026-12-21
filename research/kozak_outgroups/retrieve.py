"""Download small intervals from Ensembl and UCSC. Run lookup.py first."""
from lookup import names, work
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json, subprocess
mams = {'hg38', 'hetGla2', 'orcOrc1', 'canFam3', 'odoRosDiv1', 'loxAfr3', 'chrAsi1', 'dasNov3', 'monDom5', 'sarHar1', 'macEug2', 'ornAna1'}

def windows():
    # MAF positions on minus strands use distance from the right end.
    for line in Path('../evolution/region.maf').read_text().split('a score=')[1].splitlines():
        if not line.startswith('s '):
            continue
        _, id, p, n, sign, size, s = line.split()
        db, ch = id.split('.', 1)
        if db not in mams:
            continue
        pos = int(p) if sign == '+' else int(size) - int(p) - int(n)
        yield (db, db, ch, pos - 3000, pos + 3000, '-' if sign == '+' else '+', 'UCSC')
    yield ('rn7', 'rn7', 'chr20', 54419500, 54427000, '+', 'UCSC')
    yield ('mouse', 'OZ077248.1', 'chr7', 489540, 497540, '+', 'local')
    for sp in names:
        p = work / (sp + '.ens.json')
        if not p.exists():
            continue
        r = json.loads(p.read_text())
        if 'error' in r:
            continue
        ch = r['seq_region_name']
        d = r['strand']
        center = r['start'] if d == 1 else r['end']
        left, right = (150000, 70000) if d == 1 else (70000, 150000)
        yield (sp, r['assembly_name'], ch, max(0, center - left), min(546721, center + right) if ch == 'LWLT01000043.1' else center + right, '+' if d == 1 else '-', 'Ensembl')

def fetch(row):
    sp, db, ch, left, right, orient, src = row
    if src == 'local':
        return
    dest = work / (sp + '.sequence')
    if dest.exists():
        return
    url = f'https://api.genome.ucsc.edu/getData/sequence?genome={db};chrom={ch};start={left};end={right}' if src == 'UCSC' else f'https://rest.ensembl.org/sequence/region/{sp}/{ch}:{left + 1}..{right}:1?content-type=application/json'
    p = subprocess.run(['curl', '-fsSL', '--retry', '1', '--connect-timeout', '6', '--max-time', '22', url], capture_output=True)
    if p.returncode:
        print(sp, p.stderr[:110], flush=True)
        return
    r = json.loads(p.stdout)
    s = r['dna' if src == 'UCSC' else 'seq'].upper()
    assert len(s) == right - left
    if src == 'Ensembl':
        assert db in r['id']
    dest.write_text(s)
    print(sp, len(s), flush=True)
if __name__ == '__main__':
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(fetch, windows()))
