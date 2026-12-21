"""Exploratory only. Test proximity of membrane lipid particles to the reference pose."""
import sys
from pathlib import Path
import numpy as np
from reference import ANGLES, EXPECTED_SITE, PUMP, SLICE, atoms, delta, reference, save

root = Path(sys.argv[1])
_, site, target, _ = reference(root/'4h1w.pdb')
pl = atoms(root/'pump2'/'pumpCG.pdb')
bb = [k for k, l in enumerate(pl) if l[12:16].strip() == 'BB']
indices = [bb[PUMP.index(i)] for i in EXPECTED_SITE]
rows = []
for angle in ANGLES:
    for label in ['sln', 'scr']:
        run = label+str(angle)
        for step in ['box','min','eq','md']:
            file = root/run/(step+'.gro')
            lines = file.read_text().splitlines()
            box = np.array(lines[-1].split(), float)[:3]
            lines = lines[2:-1]
            x = np.array([list(map(float, l[20:44].split())) for l in lines])
            # Fit the crystal pump to the model pump. Transfer the experimental peptide with it.
            p = x[indices]
            p = p[0]+delta(p-p[0],box)
            a, b = site.mean(0), p.mean(0)
            u, _, vt = np.linalg.svd((site-a).T@(p-b))
            rot = u @ np.diag([1, 1, np.sign(np.linalg.det(u@vt))]) @ vt
            pos = (target-a)@rot+b
            mask = [l[5:10].strip()=='POPC' for l in lines]
            d = np.linalg.norm(delta(pos[:, None, :]-x[mask], box),axis=2)
            n = d.min(axis=1)
            rows.append([run, step, round(n.min(), 5), *[int(np.sum(n < s)) for s in (.3,.4,.5)],
                         ' '.join(str(i) for i,v in zip(SLICE,n) if v < .4)])
save('lipids', 'run stage nearest_nm positions_03 positions_04 positions_05 B_residues_04', rows)
