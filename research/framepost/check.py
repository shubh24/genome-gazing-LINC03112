"""Verify the saved PhyloCSF region overlaps offline, independent of scan.py."""
import csv
from collections import Counter
from pathlib import Path

here = Path(__file__).resolve().parent


def read(file):
    with (here / file).open(newline='') as stream:
        return list(csv.DictReader(stream))


sources = read('sources.csv')
assert [(s['gencode'], int(s['rows']), int(s['bytes'])) for s in sources] == [
    ('23', 73812, 29569546), ('27', 51479, 18149258)
]
assert all(len(bytes.fromhex(s['sha256'])) == 32 for s in sources)
regions = read('regions.csv')
assert Counter(r['gencode'] for r in regions) == {'23': 3, '27': 11}
assert len({(r['gencode'], r['id']) for r in regions}) == len(regions)

# Spell out the translated positions on the minus strand. Omit both stop triplets.
bases = {'A': list(range(2584154, 2584028, -1)), 'B': list(range(2584260, 2584041, -1))}
assert len(bases['A']) == 126 and len(bases['B']) == 219
hits = []
for r in regions:
    v, rank, chrom = r['gencode'], int(r['rank']), r['chromosome']
    assert chrom in ('chrX', 'chrY') and r['strand'] in ('+', '-')
    assert 1000 < rank <= int(next(s['rows'] for s in sources if s['gencode'] == v))
    positions = list(range(int(r['start']), int(r['end']) + 1))
    assert len(positions) == 3 * int(r['codons'])
    if r['strand'] == '-':
        positions.reverse()
    for name, sequence in bases.items():
        shared = sorted(set(positions).intersection(sequence), reverse=True)
        assert len(shared) == int(r[name + '_bases'])
        # Compare the position within each triplet at every shared base.
        in_frame = bool(shared) and r['strand'] == '-' and all(
            positions.index(b) % 3 == sequence.index(b) % 3 for b in shared
        )
        assert int(in_frame) == int(r[name + '_frame'])
        if in_frame:
            assert len(shared) % 3 == 0
            first = sequence.index(shared[0]) // 3 + 1
            last = sequence.index(shared[-1]) // 3 + 1
            hits.append((v, rank, chrom, name, first, last))
assert sorted(hits) == [
    ('23', 33946, 'chrY', 'A', 1, 42),
    ('23', 43806, 'chrX', 'A', 18, 42),
    ('27', 15033, 'chrX', 'A', 1, 42),
    ('27', 18912, 'chrY', 'A', 1, 42),
    ('27', 34071, 'chrX', 'B', 1, 23),
]
print('Verified 14 public PhyloCSF intervals, four A frame matches and one partial B match.')
