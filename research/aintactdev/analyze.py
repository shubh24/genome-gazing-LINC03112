"""Screen PXD008795 uncut human neural peptide peak lists. Python 3.11+."""

import csv
import gzip
import hashlib
import itertools
import random
import sys
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree as E

from fetch import scan

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "aintact"))
from review import ACETYL, MASS, OXYGEN, WATER, A, score

H = 1.007276467
CAM = 57.021465
PPM = 10
TOL = 0.05
BETA = "YGGFMTSEKSQTPLVTLFKNAIIKNAYKKGE"
TARGETS = {}
for kind in ("free", "cam"):
    for label, add in [
        ("base", 0),
        ("acetyl", ACETYL),
        ("oxygen", OXYGEN),
        ("both", ACETYL + OXYGEN),
    ]:
        TARGETS[kind + "_" + label] = (kind == "cam", add)


def masslist(seq, mods):
    v = [MASS[x] for x in seq]
    for pos, delta in mods:
        v[max(0, min(pos - 1, len(v) - 1))] += delta
    return v


def alist(seq, cam, add):
    return masslist(
        seq, [(0, add)] + [(i, CAM) for i, x in enumerate(seq, 1) if cam and x == "C"]
    )


def neutral(v):
    return sum(v) + WATER


def ppm(m, theory):
    return 1e6 * (m - theory) / theory


def quality(v, peaks, charge, tol=TOL):
    # Predicted b and y fragment masses come from each internal cut.
    candidates = []
    whole = neutral(v)
    for cut, b in enumerate(itertools.accumulate(v[:-1]), 1):
        for series, m in (("b", b), ("y", whole - b)):
            for z in range(1, min(charge, 2) + 1):
                q = m / z + H
                i = bisect_left(peaks, q - tol)
                while i < len(peaks) and peaks[i] <= q + tol:
                    candidates.append((abs(q - peaks[i]), i, series, cut, z))
                    i += 1
    marks = set()
    used = set()
    for _, i, series, cut, z in sorted(candidates):
        if i in used or (series, cut, z) in marks:
            continue
        marks.add((series, cut, z))
        used.add(i)
    b = {cut for side, cut, z in marks if side == "b"}
    y = {cut for side, cut, z in marks if side == "y"}
    cuts = b | y
    ok = (
        len(cuts) >= 6
        and len(b) >= 2
        and len(y) >= 2
        and min(cuts) <= 10
        and max(cuts) >= len(v) - 10
    )
    return len(cuts), int(ok), b, y


def records(path):
    n = 0
    with path.open() as f:
        for line in f:
            if line.startswith("BEGIN IONS"):
                params = {}
                peaks = []
            elif line.startswith("END IONS"):
                assert params["TITLE"] == "index=" + str(n)
                yield (
                    n,
                    float(params["PEPMASS"].split()[0]),
                    int(params["CHARGE"].strip("+")),
                    sorted(peaks),
                )
                n += 1
            elif line.strip():
                if "=" in line:
                    k, val = line.strip().split("=", 1)
                    params[k] = val
                else:
                    peaks.append(float(line.split()[0]))


def study(filename):
    if filename.startswith("CORTEX"):
        return "WA09_cortical"
    if filename.startswith("POMC"):
        return "HUES9_hypothalamic"
    return "adult_brain"


def ids(file):
    with gzip.open(file) as stream:
        doc = E.parse(stream)
    info = {
        x.get("id"): x.get("location").split("/")[-1]
        for x in doc.findall(".//{*}SpectraData")
    }
    cys = any(
        x.get("fixedMod") == "true"
        and x.get("residues") == "C"
        and abs(float(x.get("massDelta")) - CAM) < 1e-5
        for x in doc.findall(".//{*}SearchModification")
    )
    seqs = {}
    for node in doc.findall(".//{*}Peptide"):
        seq = node.findtext("{*}PeptideSequence")
        mods = tuple(
            sorted(
                (int(m.get("location")), float(m.get("monoisotopicMassDelta")))
                for m in node.findall("{*}Modification")
            )
        )
        assert sum(1 for _, delta in mods if abs(delta - CAM) < 1.0e-5) == (
            seq.count("C") if cys else 0
        )
        seqs[node.get("id")] = (seq, mods)
    records = defaultdict(list)
    for result in doc.findall(".//{*}SpectrumIdentificationResult"):
        name = info[result.get("spectraData_ref")]
        index = int(result.get("spectrumID").removeprefix("index="))
        asgn = [
            x
            for x in result.findall("{*}SpectrumIdentificationItem")
            if x.get("passThreshold") == "true" and x.get("rank") == "1"
        ]
        for it in asgn:
            seq, mods = seqs[it.get("peptide_ref")]
            rec = (
                seq,
                mods,
                int(it.get("chargeState")),
                float(it.get("experimentalMassToCharge")),
            )
            records[name, index].append(rec)
    return info, cys, records


def table(name, header, values):
    with (HERE / (name + ".csv")).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(values)


def tags(seq):
    return {seq[i : i + 8].replace("I", "L") for i in range(len(seq) - 7)}


def inspect(root, adult=False):
    rows = scan(root)
    byname = {r["fileName"]: r for r in rows}
    source = []
    files = {}
    assignments = {}

    def validate(file, group):
        r = byname[file.name]
        data = file.read_bytes()
        n = len(gzip.decompress(data)) if file.suffix == ".gz" else len(data)
        assert n == int(r["fileSizeBytes"])
        assert hashlib.sha1(data).hexdigest() == r["checksum"]
        source.append(
            [
                group,
                file.name,
                len(data),
                n,
                r["checksum"],
                hashlib.sha256(data).hexdigest(),
            ]
        )

    reported = set()
    adult_rows = []
    for x in sorted(byname):
        if not x.endswith(".mzid.gz"):
            continue
        g = study(x)
        if g == "adult_brain" and not adult:
            continue
        validate(root / x, g)
        info, cam, asgn = ids(root / x)
        if g == "adult_brain":
            reported.update(
                seq for collection in asgn.values() for seq, *_ in collection
            )
            adult_rows.append([x, len(info), len(asgn)])
            continue
        for name in info.values():
            assert name not in files
            files[name] = (g, cam)
        assignments.update(asgn)
    if adult:
        assert len(adult_rows) == 5
        table(
            "adult_tables",
            "identification_file peak_files_referenced assigned_spectra",
            adult_rows,
        )
        table(
            "adult_chains",
            "reported_chains length42 full_A any8",
            [
                [
                    len(reported),
                    sum(len(s) == 42 for s in reported),
                    sum(A.replace("I", "L") in s.replace("I", "L") for s in reported),
                    sum(bool(tags(s) & tags(A)) for s in reported),
                ]
            ],
        )
    assert len(files) == 6
    groups = sorted({v[0] for v in files.values()})
    status = defaultdict(Counter)
    sets = defaultdict(set)
    events = defaultdict(list)
    file_rows = []
    precision = defaultdict(Counter)
    rivals = []
    for name, (grp, cam) in sorted(files.items()):
        validate(root / name, grp)
        tall = Counter()
        for idx, mz, z, peaks in records(root / name):
            assert z > 0
            tall["spectra"] += 1
            obs = (mz - H) * z
            assigned = assignments.get((name, idx), [])
            if assigned:
                tall["assigned"] += 1
                for seq, mods, charge, pm in assigned:
                    assert z == charge and abs(pm - mz) < 0.001, (
                        name,
                        idx,
                        pm,
                        mz,
                        charge,
                        z,
                    )
                    sets[grp].add(seq)
            if len(assigned) == 1:
                seq, mods, charge, pm = assigned[0]
                categories = []
                if 35 <= len(seq) <= 49:
                    categories.append("len35_49")
                if len(seq) == 42:
                    categories.append("exact42")
                if seq == BETA:
                    categories.append("beta_endorphin")
                if categories:
                    v = masslist(seq, mods)
                    match = int(abs(ppm(obs, neutral(v))) <= PPM)
                    _cuts, ok, _, _ = quality(v, peaks, z)
                    if len(seq) == 42 and grp != "adult_brain" and match:
                        rng = random.Random(103017)
                        middle = list(v[1:-1])
                        trials = []
                        for _ in range(99):
                            rng.shuffle(middle)
                            trials.append([v[0], *middle, v[-1]])
                        for tol in [TOL, 0.01]:
                            real, passed, *_ = quality(v, peaks, z, tol)
                            scores = [quality(v2, peaks, z, tol)[:2] for v2 in trials]
                            better = sum(n >= real for n, _ in scores)
                            precision[grp, tol].update(
                                {
                                    "controls": 1,
                                    "passed": passed,
                                    "decoys": len(scores),
                                    "decoy_pass": sum(ok2 for _, ok2 in scores),
                                    "above_all": int(better == 0),
                                    "above_and_pass": int(passed and not better),
                                }
                            )
                    for cat in categories:
                        status[grp, cat].update(
                            {"assigned": 1, "compatible": match, "passed": ok * match}
                        )
            if not 4750 <= obs <= 5020:
                continue
            for label, (usecam, delta) in TARGETS.items():
                v = alist(A, usecam, delta)
                diff = ppm(obs, neutral(v))
                if abs(diff) > PPM:
                    continue
                k, ok, b, y = quality(v, peaks, z)
                if assigned:
                    for candidate, ms, _, _ in assigned:
                        vec = masslist(candidate, ms)
                        val, qual, *_ = quality(vec, peaks, z)
                        rivals.append(
                            [
                                grp,
                                label,
                                z,
                                k,
                                ok,
                                candidate,
                                f"{ppm(obs, neutral(vec)):.4f}",
                                val,
                                qual,
                            ]
                        )
                events[grp, label].append((k, ok, diff, z, peaks, b, y, len(assigned)))
                tall["candidates"] += 1
                tall["passed"] += ok
        file_rows.append(
            [
                grp,
                name,
                int(cam),
                tall["spectra"],
                tall["assigned"],
                tall["candidates"],
                tall["passed"],
            ]
        )
        print(name, dict(tall), flush=True)
    assert sum(row[4] for row in file_rows) == len(assignments)
    table(
        "competition",
        "group target charge A_cuts A_passed reported_chain reported_ppm reported_cuts reported_passed",
        rivals,
    )
    stats = []
    for (g, t), ctr in sorted(precision.items()):
        stats.append(
            [
                g,
                t,
                *[
                    ctr[k]
                    for k in [
                        "controls",
                        "passed",
                        "decoys",
                        "decoy_pass",
                        "above_all",
                        "above_and_pass",
                    ]
                ],
            ]
        )
    table(
        "specificity",
        "group tolerance_Da controls passed decoys decoys_passed more_than_all passed_and_more_than_all",
        stats,
    )
    table("inputs", "group file bytes size_from_PRIDE sha1 sha256", sorted(source))
    table(
        "coverage", "group file fixed_CAM spectra assigned compatible passed", file_rows
    )
    sums = []
    cnt = []
    hits = []
    controls = []
    for g in groups:
        gcam = next(cam for grp, cam in files.values() if grp == g)
        assert all(cam == gcam for grp, cam in files.values() if grp == g)
        s = sets[g]
        scores = [score(x) for x in s if len(x) >= 19]
        sums.append(
            [
                g,
                len(s),
                sum(len(x) == 42 for x in s),
                sum("C" in x for x in s),
                sum(A.replace("I", "L") in x.replace("I", "L") for x in s),
                sum(bool(tags(x) & tags(A)) for x in s),
                len(scores),
                sum(t >= score(A) for t in scores),
                round(max(scores) / 190, 4),
            ]
        )
        for cat in ("len35_49", "exact42", "beta_endorphin"):
            c = status[g, cat]
            controls.append([g, cat, c["assigned"], c["compatible"], c["passed"]])
        for label, (cam, delta) in TARGETS.items():
            sub = events[g, label]
            cnt.append(
                [
                    g,
                    label,
                    int(cam == gcam),
                    f"{neutral(alist(A, cam, delta)):.6f}",
                    len(sub),
                    sum(bool(x[-1]) for x in sub),
                    max((x[0] for x in sub), default=0),
                    sum(x[1] for x in sub),
                ]
            )
            for k, ok, diff, z, peaks, b, y, other in sub:
                rng = random.Random(103017)
                middle = list(A[1:-1])
                n = 0
                strict, good, *_ = quality(alist(A, cam, delta), peaks, z, 0.01)
                n_strict = 0
                for _ in range(999):
                    rng.shuffle(middle)
                    v = alist(A[0] + "".join(middle) + A[-1], cam, delta)
                    n += quality(v, peaks, z)[0] >= k
                    n_strict += quality(v, peaks, z, 0.01)[0] >= strict
                hits.append(
                    [
                        g,
                        label,
                        z,
                        f"{diff:.4f}",
                        len(peaks),
                        k,
                        " ".join(map(str, sorted(b))),
                        " ".join(map(str, sorted(y))),
                        ok,
                        int(bool(other)),
                        n,
                        strict,
                        good,
                        n_strict,
                    ]
                )
    table(
        "sequences",
        "group different_chains length42 with_cysteine full_A any8 eligible19 hydrophobic_as_A max_mean_KD",
        sums,
    )
    table(
        "targets",
        "group target study_setting neutral_Da mass_compatible assigned max_cuts passed",
        cnt,
    )
    table(
        "candidates",
        "group target charge error_ppm peaks cuts b_sites y_sites passed assigned shuffles_at_least strict_cuts strict_passed strict_shuffles_at_least",
        hits,
    )
    table(
        "controls", "group control single_assignments mass_compatible passed", controls
    )


if __name__ == "__main__":
    inspect(Path(sys.argv[1]), "--include-adult-tables" in sys.argv)
