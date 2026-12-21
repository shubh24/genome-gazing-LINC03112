"""Check whether the reference can be scored in this representation. No time evolution."""
from pathlib import Path
import sys
import csv
import numpy as np
from reference import reference, atoms, pose, save, PUMP, EXPECTED_SITE, SLICE

root = Path(sys.argv[1])
pairs, site, target, _ = reference(root/'4h1w.pdb')


def xyz(l):
    return np.array([float(l[k:k + 8]) for k in (30, 38, 46)]) / 10


def check(name, a, b):
    direct = sum(np.linalg.norm(a[i]-b[j]) <= .8 for i, j in pairs)
    vals = pose(np.array([a[i] for i in EXPECTED_SITE]), np.array([b[j] for j in SLICE]),
                site, target, np.repeat(9, 3))
    return [name, direct, *np.round(vals, 6)]


pdb = atoms(root/'opm4h1w.pdb')
a, b = [{int(l[22:26]): xyz(l) for l in pdb if l[21] == chain and l[12:16].strip() == 'CA'}
        for chain in ('A', 'B')]
rows = [check('oriented_reference', a, b)]
assert rows[0][1] == 28 and rows[0][3] < .001
for r in csv.DictReader((root/'placement.csv').open()):
    d = root / r['run']
    bb = [xyz(l) for l in atoms(d/'all.pdb') if l[12:16].strip() == 'BB']
    a = dict(zip(PUMP, bb[:-21], strict=True))
    b = dict(zip(range(7, 28), bb[-21:], strict=True))
    rows.append(check(r['run']+'_start', a, b))
    # Reverse the translation only. This ignores all side-chain overlaps.
    shift = np.array([0., float(r['shift_y_A'])/10, 0.])
    rows.append(check(r['run']+'_unshifted', a, {j: x-shift for j, x in b.items()}))
save('pair_placement', 'case recovered_pairs site_rmsd_nm peptide_rmsd_nm center_offset_nm axis_error_degrees turn_error_degrees', rows)
