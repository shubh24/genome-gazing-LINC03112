"""Compare predicted intact and fragment masses in the target study."""

import csv
import hashlib
import json
import random
import sys
import time
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path

from fetch import CHUNK, KEY

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "aintact"))
from review import AB40, AB42, ACETYL, MASS, OXYGEN, PPM, WATER, A

FORMS = {
    "A": (A, 0),
    "A_acetyl": (A, ACETYL),
    "A_oxygen": (A, OXYGEN),
    "A_both": (A, ACETYL + OXYGEN),
    "Abeta40": (AB40, 0),
    "Abeta42": (AB42, 0),
}


def neutral(seq, delta=0):
    return sum(MASS[x] for x in seq) + WATER + delta


EXPECTED = {k: neutral(*pair) for k, pair in FORMS.items()}


def output(name, header, rows):
    with open(name + ".csv", "w", newline="") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def digest(s):
    return hashlib.sha256(s).hexdigest()


def val(header, tag):
    i = header.index(tag) + len(tag)
    return header[i : header.index(b"\r\n", i)]


def measure(data, n):
    name = val(data, b"MZML_FILE_NAME=")
    precursors = val(data, b"PRECURSOR_MONOISOTOPIC_MASS=")
    masses = [float(p) for p in precursors.split(b":") if p]
    found = []
    for m in masses:
        if 4300 < m < 4900:
            for label, m0 in EXPECTED.items():
                if abs(m - m0) <= m0 * PPM / 1e6:
                    found.append((label, m))
    assigned = b"PROTEIN_ACCESSION=\r\n" not in data
    if not found:
        return name, assigned, None
    s = val(data, b"MS2_SCAN=")
    peaks = [
        float(x.split(b"\t")[0])
        for x in data.split(b"\r\n")
        if x and x[:1].isdigit() and b"\t" in x
    ]
    return (
        name,
        assigned,
        [
            n,
            name.decode(),
            s.decode(),
            found,
            sorted(peaks),
            val(data, b"PROTEIN_ACCESSION=").decode(),
            val(data, b"DATABASE_SEQUENCE=").decode(),
            val(data, b"PROTEOFORM=").decode(),
        ],
    )


def expected(root):
    with (root / "human.tsv").open() as f:
        rows = [
            r
            for r in csv.DictReader(f, delimiter="\t")
            if r["Dataset_id"] == "MSV000093728"
        ]
    assert len(rows) == 204
    assert all(
        r["Dissociation"] == "CID" and r["Cysteine_protection"] == "None" for r in rows
    )
    return {r["MZML_file_name"].encode(): int(r["#MS/MS_spectra"]) for r in rows}


def collect(root, wait=False):
    lo, hi = json.loads((root / "limits.json").read_text())
    files = expected(root)
    counts = Counter()
    hits = []
    hashes = []
    tail = b""
    for i in range(lo, hi + 1):
        file = root / f"{i}.msalign"
        while wait and not file.exists():
            time.sleep(2)
        data = file.read_bytes()
        assert len(data) == CHUNK
        parts = (tail + data).split(b"END IONS")
        tail = parts.pop()
        valid = assigned = nmatch = 0
        for r in parts:
            if KEY not in r:
                continue
            assert r.count(b"BEGIN IONS") == 1
            name, annotated, hit = measure(r, len(hits))
            assert name in files
            valid += 1
            counts[name] += 1
            assigned += int(annotated)
            if hit:
                hits.append(hit)
                nmatch += 1
        hashes.append(
            [i, i * CHUNK, (i + 1) * CHUNK - 1, digest(data), valid, assigned, nmatch]
        )
        if i % 10 == 0:
            print(
                "Processed through chunk",
                i,
                "spectra",
                sum(counts.values()),
                "selected",
                len(hits),
                flush=True,
            )
    assert counts == files, (
        len(counts),
        sum(counts.values()),
        len(files),
        sum(files.values()),
    )
    assert KEY not in tail
    (root / "selected.json").write_text(json.dumps(hits))
    output(
        "chunks",
        "number byte_start byte_end sha256 spectra annotated in_any_mass_window",
        hashes,
    )
    output(
        "source",
        "file bytes sha256",
        [
            [
                "human.tsv",
                (root / "human.tsv").stat().st_size,
                digest((root / "human.tsv").read_bytes()),
            ]
        ],
    )
    return hits


def getions(seq, delta):
    # Fragment masses in the deconvoluted TopRepo files are neutral.
    total = neutral(seq, delta)
    b = delta
    ions = []
    for i, x in enumerate(seq[:-1], 1):
        b += MASS[x]
        ions.append((i, b, total - b))
    return ions


def fit(ions, peaks):
    bs = []
    ys = []

    def match(m):
        error = m * PPM / 1e6
        i = bisect_left(peaks, m - error)
        return i < len(peaks) and peaks[i] <= m + error

    for i, b, y in ions:
        if match(b):
            bs.append(i)
        if match(y):
            ys.append(i)
    cuts = set(bs) | set(ys)
    return len(cuts), bs, ys


def passes(cuts, b, y, length):
    return (
        cuts >= 6
        and len(b) >= 2
        and len(y) >= 2
        and min(b + y) <= 10
        and max(b + y) >= length - 10
    )


def decoys(label, peaks, score):
    seq, delta = FORMS[label]
    rng = random.Random(723110)
    # Retain the first and last residue. All modified forms use the first residue.
    core = list(seq[1:-1])
    vals = []
    for _ in range(999):
        rng.shuffle(core)
        vals.append(fit(getions(seq[0] + "".join(core) + seq[-1], delta), peaks)[0])
    return max(vals), sum(x >= score for x in vals)


def run(selected):
    out = defaultdict(list)
    models = {k: getions(*v) for k, v in FORMS.items()}
    for n, name, scan, found, peaks, accession, listed, form in selected:
        for label in sorted({x[0] for x in found}):
            goal = EXPECTED[label]
            err = min(
                ((value - goal) * 1e6 / goal for test, value in found if test == label),
                key=abs,
            )
            seq = FORMS[label][0]
            k, b, y = fit(models[label], peaks)
            ok = passes(k, b, y, len(seq))
            out[label].append(
                (
                    n,
                    name,
                    scan,
                    err,
                    k,
                    b,
                    y,
                    int(ok),
                    accession,
                    int(listed == seq),
                    len(peaks),
                )
            )
    table = []
    examples = []
    distribution = []
    for label, goal in EXPECTED.items():
        rows = out[label]
        strong = [x for x in rows if x[7]]
        assert len({(r[1], r[2]) for r in rows}) == len(rows)
        nfiles = len({x[1] for x in strong})
        table.append(
            [
                label,
                f"{goal:.6f}",
                len(rows),
                sum(not x[8] for x in rows),
                max((x[4] for x in rows), default=0),
                len(strong),
                nfiles,
                sum(x[9] for x in rows),
                sum(x[9] for x in strong),
            ]
        )
        hist = Counter((x[4], x[7], int(bool(x[8])), x[9]) for x in rows)
        distribution.extend([label, *a, v] for a, v in sorted(hist.items()))
        ranked = sorted(
            rows,
            key=lambda x: (-x[4], -x[7], -min(len(x[5]), len(x[6])), abs(x[3]), x[0]),
        )
        best = [
            x
            for j, x in enumerate(ranked)
            if j == 0 or (label.startswith("A_") or label == "A") and x[7]
        ]
        for x in best:
            n, name, scan, err, k, b, y, ok, accession, same, npeak = x
            mx, ge = decoys(label, selected[n][4], k)
            examples.append(
                [
                    label,
                    f"{err:.4f}",
                    npeak,
                    k,
                    " ".join(map(str, b)),
                    " ".join(map(str, y)),
                    ok,
                    accession,
                    same,
                    mx,
                    ge,
                ]
            )
    output(
        "summary",
        "target mass_Da mass_compatible unassigned max_cuts passed files_with_pass annotated_same passed_same",
        table,
    )
    output(
        "cut_counts", "target cuts passed annotated same_sequence spectra", distribution
    )
    output(
        "best",
        "target mass_error_ppm peaks cuts b_cut_positions y_cut_positions passed original_accession same_sequence max_shuffle_cuts shuffles_at_least_as_high",
        examples,
    )


if __name__ == "__main__":
    work = Path(sys.argv[1])
    if "--reuse" in sys.argv:
        selected = json.loads((work / "selected.json").read_text())
    else:
        selected = collect(work)
    run(selected)
