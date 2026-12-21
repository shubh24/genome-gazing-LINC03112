"""E114. Align PXD027456 scan times without the form 18 peptide assignments."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
import zlib
from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import median

from phases import check_phases

HERE = Path(__file__).resolve().parent
E102 = HERE.parent / 'afractions'
GROUP = {b'EITALAPSTMK': 'actin', b'ELLAVPDNYK': 'ELLAVPDNYK', b'': 'unassigned'}
EXCLUDE = set(GROUP) | {b'MQSLISPVTK'}
KNOWN = ('actin', 'ELLAVPDNYK')
UNKNOWN = 'unassigned'
N = 31
LIMITS = (0.25, 0.5, 1.0, 2.0)


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def fmt(x):
    if x is None or x == math.inf:
        return ''
    return f'{x:.6f}' if isinstance(x, float) else x


def write(name, header, rows):
    with (HERE / (name + '.csv')).open('w', newline='') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow(header.split())
        for row in rows:
            assert len(header.split()) == len(row)
            out.writerow([fmt(x) for x in row])


def percentile(xs, p=0.95):
    return sorted(xs)[math.ceil(p * len(xs)) - 1]


def lines(folder):
    expected, = read(E102 / 'source.csv')
    inflater = zlib.decompressobj(-15)
    digest = hashlib.sha256()
    crc = nbytes = 0
    prev = b''
    for start in range(0, 343590950, 8000000):
        block = folder / f'block_{start}'
        assert block.stat().st_size == min(8000000, 343590950 - start), block.name
        with block.open('rb') as stream:
            while (data := stream.read(1048576)):
                part = inflater.decompress(data)
                digest.update(part)
                crc = zlib.crc32(part, crc)
                nbytes += len(part)
                rows = (prev + part).split(b'\n')
                prev = rows.pop()
                yield from rows
    assert not prev and inflater.eof and (digest.hexdigest() == expected['sha256'])
    assert nbytes == int(expected['bytes']) and crc == int(expected['zip_crc32'])


@dataclass
class Scan:
    key: str
    scan: int
    z: int
    group: str
    rt: float
    ppm: float
    dt: float = math.nan
    index: int = 0
    aligned: float = 0

    @property
    def brain(self):
        return self.key[-2]

    @property
    def fraction(self):
        return self.key[-1]


def collect(folder):
    """Retain mass matches in E111 order and unrelated reference sequences."""
    data = json.loads((folder / 'files.json').read_bytes())
    names = {Path(k['fileName']).stem.encode() for k in data if k['fileName'].endswith('.raw')}
    assert len(names) == 70 and len({x[-2:-1] for x in names}) == 10
    form = read(E102 / 'forms.csv')[18]
    assert form['form'] == '18' and form['sequence'] == 'MQSLISPVTK'
    target = float(form['neutral_Da'])
    stream = lines(folder)
    columns = next(stream).decode().strip().split('\t')
    labels = ['Raw file', 'Scan number', 'Retention time', 'Charge', 'Mass', 'Identified', 'Sequence', 'Modifications']
    raw, scan, rt, z, mass, ident, seq, mod = [columns.index(x) for x in labels]
    delta_time = columns.index('Precursor apex offset time')
    delta_index = columns.index('Precursor apex offset')
    cycle = columns.index('MS scan index')
    runs = {}
    repeated = defaultdict(lambda: defaultdict(list))
    reserved = {}
    targets = []
    anchor = defaultdict(lambda: defaultdict(list))
    counts = Counter()
    for line in stream:
        row = line.split(b'\t')
        name = row[raw]
        if name not in runs:
            if name.endswith(b' (1)'):
                runs[name] = None
            else:
                token, = [s for s in names if name.endswith(s)]
                runs[name] = token.decode()
        key = runs[name]
        if not key:
            counts['duplicate'] += 1
            continue
        counts['all'] += 1
        charge = int(row[z])
        m = float(row[mass])
        if charge <= 0 or not math.isfinite(m):
            continue
        counts['usable'] += 1
        observed = row[seq].strip()
        time = float(row[rt])
        delta = (m / target - 1) * 1000000.0
        if abs(delta) <= 5:
            assert math.isfinite(time) and bool(observed) == (row[ident] == b'+')
            targets.append(Scan(key, int(row[scan]), charge, GROUP[observed], time, delta, float(row[delta_time])))
        if charge == 2 and observed not in EXCLUDE and (row[ident] == b'+') and (row[mod].strip() == b'Unmodified') and math.isfinite(time):
            anchor[observed][key].append(time)
            if observed not in reserved:
                reserved[observed] = hold(observed)
            if reserved[observed]:
                dt = float(row[delta_time])
                if math.isfinite(dt):
                    repeated[observed][key].append((time, dt, int(row[cycle]), int(row[delta_index])))
    assert len(runs) == 71 and len(set(runs.values())) == 71
    assert counts == {'all': 3922726, 'duplicate': 50741, 'usable': 3693166}
    assert len({(r.key, r.scan) for r in targets}) == len(targets) == 299
    assert Counter((r.group for r in targets)) == {'actin': 183, 'ELLAVPDNYK': 54, 'unassigned': 62}
    targets.sort(key=lambda r: (r.key, r.scan))
    for i, r in enumerate(targets):
        r.index = i
    if (folder / 'jobs.json').exists():
        for r, s in zip(targets, json.loads((folder / 'jobs.json').read_bytes()), strict=True):
            assert (r.index, r.key, r.scan, r.z, r.group, r.rt) == (s['index'], s['key'], s['scan'], s['z'], s['class'], s['rt'])
    filtered = {seq: {key: median(times) for key, times in runs.items()} for seq, runs in anchor.items() if len(runs) >= 35}
    return (targets, filtered, {s: v for s, v in repeated.items() if s in filtered})


def hold(seq):
    return int.from_bytes(hashlib.sha256(seq).digest(), 'big') % 5 == 0


class Clock:
    """Shift a time by the median offset of the 31 closest training peptides."""

    def __init__(self, anchors):
        assert len(anchors) >= N
        self.ref = sorted(anchors)
        self.times = [t for t, _ in self.ref]

    def align(self, t):
        k = bisect_left(self.times, t)
        window = self.ref[max(0, k - N):k + N]
        closest = sorted(window, key=lambda r: abs(r[0] - t))[:N]
        return t + median((offset for _, offset in closest))


def calibrate(targets, anchors):
    """Learn corrections on training sequences. Set T on held sequences."""
    training = defaultdict(list)
    held = []
    for seq, runs in anchors.items():
        if hold(seq):
            held.append(runs)
            continue
        ref = median(runs.values())
        for run, time in runs.items():
            training[run].append((time, ref - time))
    assert len(training) == 70 and held
    clocks = {k: Clock(a) for k, a in training.items()}
    counts = [len(v) for v in training.values()]
    raw = []
    aligned = []
    for runs in held:
        errors = {k: clocks[k].align(t) for k, t in runs.items()}
        for k, t in runs.items():
            raw.append(abs(t - median((time for r, time in runs.items() if r != k))))
            aligned.append(abs(errors[k] - median((time for r, time in errors.items() if r != k))))
    tolerance = max(0.5, percentile(aligned))
    write(
        'alignment',
        'runs training_peptides min_per_run median_per_run max_per_run held_peptides '
        'held_run_medians raw_median_min raw_p95_min aligned_median_min aligned_p95_min'
        ' T_min',
        [
            [
                len(training),
                len(anchors) - len(held),
                min(counts),
                median(counts),
                max(counts),
                len(held),
                len(raw),
                median(raw),
                percentile(raw),
                median(aligned),
                percentile(aligned),
                tolerance,
            ],
        ],
    )
    for r in targets:
        r.aligned = clocks[r.key].align(r.rt)
    return (tolerance, clocks)


def centers(scans, group, omit=None, field='aligned'):
    by_run = defaultdict(list)
    for s in scans:
        if s.group == group and s.brain != omit:
            by_run[s.key].append(getattr(s, field))
    return [median(v) for v in by_run.values()]


@dataclass
class Point:
    s: Scan
    raw_a: float
    raw_e: float
    same_z: float
    aligned_a: float
    aligned_e: float

    @property
    def nearest(self):
        return min(self.raw_a, self.raw_e)

    @property
    def best(self):
        return min(self.aligned_a, self.aligned_e)

    def separate(self, t):
        return self.nearest > t and self.best > t

    def flag(self, t):
        a = self.aligned_a <= t
        e = self.aligned_e <= t
        if a and e:
            return 'both'
        if a:
            return KNOWN[0]
        if e:
            return KNOWN[1]
        if self.nearest <= t:
            return 'local_only'
        return 'separate'


def points(scans):
    """Exclude this brain from both centers. Exclude this scan from local controls."""
    ref = {(g, brain): median(centers(scans, g, brain)) for g in KNOWN for brain in {s.brain for s in scans}}
    for r in scans:
        local = [s for s in scans if s.key == r.key and s.group in KNOWN and (s != r)]
        raw = [min((abs(s.rt - r.rt) for s in local if s.group == g), default=math.inf) for g in KNOWN]
        same = min((abs(s.rt - r.rt) for s in local if s.z == r.z), default=math.inf)
        aligned = [abs(r.aligned - ref[g, r.brain]) for g in KNOWN]
        yield Point(r, *raw, same, *aligned)


def support(points):
    return (len(points), len({p.s.key for p in points}), len({p.s.brain for p in points}))


def best_window(points, t):
    """Find maximum brain support. Prefer more runs, more scans, then earlier time."""
    options = [[]]
    for p in points:
        options.append([q for q in points if q.s.z == p.s.z and 0 <= q.s.aligned - p.s.aligned <= 2 * t])
    return max(options, key=lambda pts: (support(pts)[::-1], -min((p.s.aligned for p in pts), default=0)))


def summarize(scans, t, prefix=''):
    """Report raw scan times or peak maximum estimates. Run both through the same checks."""
    pp = list(points(scans))
    limits = [('primary', t)] + [(str(v), v) for v in LIMITS]
    unknown = [p for p in pp if p.s.group == UNKNOWN]
    write(
        prefix + 'times',
        'index fraction charge group ppm scan_min aligned_min local_actin_min '
        'local_other_min local_same_z_min aligned_actin_min aligned_other_min primary',
        [[
            p.s.index,
            p.s.fraction,
            p.s.z,
            p.s.group,
            p.s.ppm,
            p.s.rt,
            p.s.aligned,
            p.raw_a,
            p.raw_e,
            p.same_z,
            p.aligned_a,
            p.aligned_e,
            p.flag(t),
        ] for p in pp],
    )
    checks = []
    for g in KNOWN:
        known = [p for p in pp if p.s.group == g]
        raw = centers(scans, g, field='rt')
        aligned = centers(scans, g)
        for label, w in limits:
            own = [p.aligned_a if g == KNOWN[0] else p.aligned_e for p in known]
            other = [p.aligned_e if g == KNOWN[0] else p.aligned_a for p in known]
            checks.append(
                [
                    g,
                    label,
                    w,
                    *support(known),
                    median(raw),
                    median(aligned),
                    median(own),
                    percentile(own),
                    sum((d <= w for d in own)),
                    sum((b <= w for b in other)),
                    sum((a < b and a <= w for a, b in zip(own, other))),
                    sum((p.flag(w) == 'both' for p in known)),
                    sum((p.best > w for p in known)),
                ],
            )
    write(
        prefix + 'controls',
        'group rule T_min scans runs brains raw_center_min aligned_center_min '
        'abs_median_min abs_p95_min own_near other_near own_closer_near both_near '
        'neither_near',
        checks,
    )
    stats = []
    windows = []
    for label, w in limits:
        counts = Counter((p.flag(w) for p in unknown))
        separate = [p for p in unknown if p.separate(w)]
        assert counts['separate'] == len(separate)
        stats.append(
            [
                label,
                w,
                *support(unknown),
                sum((p.nearest == math.inf for p in unknown)),
                sum((p.nearest <= w for p in unknown)),
                sum((p.same_z == math.inf for p in unknown)),
                sum((p.same_z <= w for p in unknown)),
                sum((p.raw_a <= w for p in unknown)),
                sum((p.raw_e <= w for p in unknown)),
                *[counts[k] for k in (*KNOWN, 'both', 'local_only')],
                *support(separate),
            ],
        )
        for z in sorted({p.s.z for p in unknown}):
            sel = [p for p in separate if p.s.z == z]
            top = best_window(sel, w)
            values = [p.s.aligned for p in top]
            windows.append(
                [
                    label,
                    w,
                    z,
                    *support(sel),
                    *support(top),
                    min(values, default=None),
                    max(values, default=None),
                    *support([p for p in top if p.nearest < math.inf]),
                    ' '.join((str(p.s.index) for p in top)),
                ],
            )
    write(
        prefix + 'proximity',
        'rule T_min unassigned runs brains no_local local_near no_local_same_z '
        'local_same_z_near local_actin local_other aligned_actin_only '
        'aligned_other_only aligned_both local_only separate separate_runs '
        'separate_brains',
        stats,
    )
    write(
        prefix + 'windows',
        'rule T_min charge separate runs brains best_scans best_runs best_brains '
        'low_min high_min local_reference_scans local_reference_runs '
        'local_reference_brains indices',
        windows,
    )


def offset_controls(repeated):
    """Validate the direction of time and scan offsets on repeated assignments."""
    pairs = []
    for runs in repeated.values():
        for peaks in runs.values():
            peaks.sort()
            for (a, da, i, di), (b, db, j, dj) in zip(peaks, peaks[1:]):
                if b - a <= 2:
                    pairs.append((b - a, db - da, j - i, dj - di))
    tests = []
    for sign in (0, -1, 1):
        gaps = [abs(t + sign * dt) for t, dt, _, _ in pairs]
        coincident = sum((i - sign * di == 0 for _, _, i, di in pairs))
        tests.append([sign, -sign, len(pairs), median(gaps), percentile(gaps), sum((x <= 0.05 for x in gaps)), coincident])
    write('offset_control', 'time_sign index_sign pairs median_gap_min p95_gap_min within_0_05_min same_estimated_scan', tests)
    best = min(tests, key=lambda x: x[3])
    return best[0] if best[3] < 0.5 * tests[0][3] and best[6] > tests[0][6] else 0


def run(folder):
    targets, anchors, repeated = collect(folder)
    tolerance, clocks = calibrate(targets, anchors)
    summarize(targets, tolerance)
    check_phases(targets, repeated, tolerance, (points, support, best_window, centers, write))
    sign = offset_controls(repeated)
    if sign:
        adjusted = []
        for r in targets:
            if not math.isfinite(r.dt):
                continue
            t = r.rt + sign * r.dt
            adjusted.append(Scan(r.key, r.scan, r.z, r.group, t, r.ppm, r.dt, r.index, clocks[r.key].align(t)))
        summarize(adjusted, tolerance, 'apex_')
        counts = []
        for g in [*KNOWN, UNKNOWN]:
            group = [p for p in points(adjusted) if p.s.group == g]
            local = [p for p in group if p.same_z < math.inf]
            counts.append([g, sum((r.group == g for r in targets)), len(group), len(local), sum((p.same_z <= 0.05 for p in local))])
        write('apex_local', 'group all_scans finite_offset same_z_local_reference same_z_local_gap_le_0_05_min', counts)
if __name__ == '__main__':
    run(Path(sys.argv[1]))
