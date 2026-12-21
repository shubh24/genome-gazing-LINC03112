"""Score 4H1W backbone contacts in saved trajectories. Run from an output directory."""
import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
from Bio.SeqUtils import seq1
from mdtraj.formats import XTCTrajectoryFile

ANGLES = [0, 90, 180, 270]
SLN = 'ELCLNFTVVLITVILIWLLVR'
RANGES = [(52, 79), (86, 116), (251, 320), (746, 816), (830, 859), (893, 991)]
PUMP = [i for a, b in RANGES for i in range(a, b + 1)]
SLICE = list(range(8, 27))
EXPECTED_SITE = [93, 96, 97, 100, 104, 797, 798, 801, 802, 805, 806, 936, 939, 940, 943, 947, 952, 953]
CHECKSUM = 'a8e52192fb64a917b80f766878f7a30fa60601ffb2da451af6aa6c0c45acbcec'


def save(name, header, rows):
    with open(name + '.csv', 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def atoms(path):
    return [l for l in path.read_text().splitlines() if l.startswith('ATOM  ')]


def reference(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == CHECKSUM
    ref = {'A': {}, 'B': {}}
    aa = {'A': {}, 'B': {}}
    for l in atoms(path):
        if l[12:16].strip() != 'CA':
            continue
        ch, i = l[21], int(l[22:26])
        assert i not in ref[ch]
        ref[ch][i] = np.array([float(l[k:k+8]) for k in (30, 38, 46)]) / 10
        aa[ch][i] = seq1(l[17:20])
    assert ''.join(aa['B'][j] for j in range(7, 28)) == SLN
    pairs = []
    rows = []
    for i, x in sorted(ref['A'].items()):
        for j in SLICE:
            dist = np.linalg.norm(x-ref['B'][j])
            if dist <= .8:
                pairs.append((i, j))
                rows.append((i, aa['A'][i], j, aa['B'][j], round(dist, 6)))
    assert len(pairs) == 28 and sorted({i for i, j in pairs}) == EXPECTED_SITE
    assert len(set(j for i, j in pairs)) == 11
    save('native_pairs', 'pump pump_aa peptide peptide_aa ca_distance_nm', rows)
    pump = np.array([ref['A'][i] for i in EXPECTED_SITE])
    peptide = np.array([ref['B'][j] for j in SLICE])
    return pairs, pump, peptide, ''.join(aa['A'][i] for i in PUMP)


def delta(x, box):
    return x - box * np.rint(x / box)


def rms(d):
    return np.sqrt(np.mean(np.sum(d*d, axis=1)))


def twist(fit, target, p, q):
    """Absolute turn about the helix axis after the smallest tilt correction."""
    u, v = p/np.linalg.norm(p), q/np.linalg.norm(q)
    axis = np.cross(u, v)
    assert u@v > -.99999  # No well-defined minimal axis for an exact reversal.
    x = fit-fit.mean(0)
    y = target-target.mean(0)
    x = x + np.cross(axis, x) + np.cross(axis, np.cross(axis, x))/(1+u@v)
    x -= (x@v)[:, None]*v
    y -= (y@v)[:, None]*v
    return abs(np.degrees(np.arctan2(np.sum(np.cross(y, x)@v), np.sum(y*x))))


def pose(pump, pep, site, target, box):
    # The anchor is near the middle of the selected site. Use its nearest images.
    anchor = pump[EXPECTED_SITE.index(100)]
    a = delta(pump-anchor, box)
    b = np.vstack([np.zeros(3), np.cumsum(delta(np.diff(pep, axis=0), box), axis=0)])
    b += a.mean(0) + delta(pep[0]+b.mean(0)-anchor-a.mean(0), box) - b.mean(0)
    a0, s0 = a.mean(0), site.mean(0)
    u, _, vt = np.linalg.svd((a-a0).T @ (site-s0))
    rot = u @ np.diag([1, 1, np.sign(np.linalg.det(u@vt))]) @ vt
    fit = (b-a0) @ rot + s0
    p = fit[-4:].mean(0)-fit[:4].mean(0)
    q = target[-4:].mean(0)-target[:4].mean(0)
    angle = np.degrees(np.arccos(np.clip(p@q/np.linalg.norm(p)/np.linalg.norm(q), -1, 1)))
    return rms((a-a0)@rot+s0-site), rms(fit-target), np.linalg.norm(fit.mean(0)-target.mean(0)), angle, twist(fit, target, p, q)


def frames(folder, n):
    for step in ('box', 'min'):
        lines = (folder/(step+'.gro')).read_text().splitlines()
        box = np.array(lines[-1].split(), float)
        assert not np.any(box[3:])
        x = np.array([list(map(float, l[20:44].split())) for l in lines[2:2+n]])
        yield step, '', x, box[:3]
    for step, duration, frequency in [('eq', 100, 2.5), ('md', 1000, 10)]:
        with XTCTrajectoryFile(str(folder/(step+'.xtc')), 'r') as f:
            xyz, times, _, cells = f.read()
        assert xyz.shape[1:] == (n, 3) and np.isfinite(xyz).all()
        assert np.allclose(times, np.arange(0, duration+frequency, frequency))
        for x, time, cell in zip(xyz, times, cells):
            box = cell.diagonal()
            assert np.allclose(cell, np.diag(box)) and np.min(box)>0
            yield step, round(float(time), 3), x.astype(float), box.astype(float)


def evaluate(root, ref):
    pairs, site, target, pumpseq = ref
    pl = atoms(root/'pump2'/'pumpCG.pdb')
    bb = [k for k, l in enumerate(pl) if l[12:16].strip() == 'BB']
    assert ''.join(seq1(pl[k][17:20]) for k in bb) == pumpseq
    mapping = dict(zip(PUMP, bb, strict=True))
    pump_idx = [mapping[i] for i in EXPECTED_SITE]
    pidx = [mapping[i] for i, j in pairs]
    records, summary, occupancy = [], [], []
    fractions = {}
    sequences = {}
    for angle in ANGLES:
        for label in ('sln', 'scr'):
            name = label+str(angle)
            path = root/name
            pel = atoms(path/'pepCG.pdb')
            sel = [k for k, l in enumerate(pel) if l[12:16].strip() == 'BB']
            seq = ''.join(seq1(pel[k][17:20]) for k in sel)
            assert sorted(seq) == sorted(SLN) and (seq == SLN) == (label == 'sln')
            assert sequences.setdefault(label, seq) == seq
            indices = dict(zip(range(7, 28), [len(pl)+k for k in sel], strict=True))
            pep_idx = [indices[j] for j in SLICE]
            qidx = [indices[j] for i, j in pairs]
            hits, errors = [], []
            for stage, t, x, box in frames(path, len(pl)+len(pel)):
                d = np.linalg.norm(delta(x[pidx]-x[qidx], box), axis=1)
                mask = d <= .80
                vals = pose(x[pump_idx], x[pep_idx], site, target, box)
                records.append([name, stage, t, int(mask.sum()), *np.round(vals, 6)])
                if stage == 'md' and 500 <= t <= 1000:
                    hits.append(mask)
                    errors.append(vals)
            assert len(hits) == 51
            counts = np.sum(hits, axis=0)
            for (i, j), count in zip(pairs, counts):
                occupancy.append([name, i, j, seq[j-7], int(count), len(hits)])
            total = len(hits)*len(pairs)
            fractions[name] = int(counts.sum())/total
            summary.append([name, seq, int(counts.sum()), total, round(fractions[name], 8),
                            *np.round(np.mean(errors, axis=0), 6)])
    gate = []
    for angle in ANGLES:
        s = fractions['sln'+str(angle)]
        c = fractions['scr'+str(angle)]
        passed = s >= .5 and s-c >= .1
        gate.append([angle, round(s, 8), round(c, 8), round(s-c, 8), int(passed)])
    ok = sum(g[-1] for g in gate) >= 3 and sum(g[-1] for g in gate if g[0]) >= 2
    diagnostic = 'site_rmsd_nm peptide_rmsd_nm center_offset_nm axis_error_degrees turn_error_degrees'
    save('pair_frames', 'run stage ps recovered_pairs '+diagnostic, records)
    save('pair_summary', 'run sequence recovered opportunities fraction '+diagnostic, summary)
    save('pair_occupancy', 'run pump peptide_position test_aa frames_hit frames', occupancy)
    save('pair_gate', 'angle sarcolipin shuffle difference pass', gate)
    print('Pass' if ok else 'Fail', gate)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('root', type=Path)
    p.add_argument('--reference-only', action='store_true')
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    ref = reference(args.root/'4h1w.pdb')
    assert max(pose(ref[1], ref[2], ref[1], ref[2], np.repeat(9., 3))) < 1e-5
    if not args.reference_only:
        evaluate(args.root, ref)
