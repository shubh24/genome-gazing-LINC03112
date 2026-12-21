"""Secondary check of A candidates with at least two cuts. Read local data only."""

import csv
import json
import sys
from pathlib import Path

import screen as s


def candidates(selected):
    for hit in selected:
        for label in sorted({item[0] for item in hit[3]}):
            if label.startswith("Ab"):
                continue
            ions = s.getions(*s.FORMS[label])
            count, b, y = s.fit(ions, hit[4])
            if count >= 2:
                yield hit, label, (count, b, y)


def record(root, hit):
    # Each chunk count includes streams ending in that chunk.
    total = 0
    with open("chunks.csv") as f:
        rows = list(csv.DictReader(f))
    for j, row in enumerate(rows):
        total += int(row["in_any_mass_window"])
        if total > hit[0]:
            break
    else:
        raise ValueError("Missing record")
    raw = []
    for part in rows[max(0, j - 1) : j + 1]:
        data = (root / (part["number"] + ".msalign")).read_bytes()
        assert s.digest(data) == part["sha256"]
        raw.append(data)
    # Match internally to the source file and scan, never print identifiers.
    rows = [
        r
        for r in b"".join(raw).split(b"END IONS")
        if b"MZML_FILE_NAME=" + hit[1].encode() + b"\r\n" in r
        and b"MS2_SCAN=" + hit[2].encode() + b"\r\n" in r
    ]
    assert len(rows) == 1
    data = rows[0]
    n = hit[0]
    assert s.KEY in data and json.loads(json.dumps(s.measure(data, n)[2])) == hit
    return data


def score(row, expected):
    masses, charges, intensities = row
    idx = min(range(len(masses)), key=lambda i: abs(masses[i] - expected))
    err = 1e6 * (masses[idx] - expected) / expected
    assert abs(err) <= s.PPM
    rank = 1 + sum(v > intensities[idx] for v in intensities)
    return [masses[idx], int(charges[idx]), round(err, 4), rank, intensities[idx]]


def shared_peaks(peaks, label, competitor):
    def matched(ions):
        return {
            (i, j)
            for i, b, y in ions
            for mass in (b, y)
            for j, peak in enumerate(peaks)
            if abs(mass - peak) <= mass * s.PPM / 1e6
        }

    target = matched(s.getions(*s.FORMS[label]))
    alt = matched(s.getions(competitor, 0))
    alt_peaks = {j for _, j in alt}
    shared = sorted({i for i, j in target if j in alt_peaks})
    remaining = sorted({i for i, j in target if j not in alt_peaks})
    return [" ".join(map(str, shared)), " ".join(map(str, remaining)), len(remaining)]


def audit(root):
    selected = json.loads((root / "selected.json").read_text())
    for hit, label, (ka, ba, ya) in candidates(selected):
        data = record(root, hit)
        peaks = hit[4]
        assert hit[5] and hit[6] == hit[7]
        competitor = hit[6]
        kc, bc, yc = s.fit(s.getions(competitor, 0), peaks)
        values = [
            [float(x) for x in s.val(data, field).split(b":")]
            for field in [
                b"PRECURSOR_MONOISOTOPIC_MASS=",
                b"PRECURSOR_CHARGE=",
                b"PRECURSOR_INTENSITY=",
            ]
        ]
        assert len(set(map(len, values))) == 1
        ta = score(values, s.EXPECTED[label])
        tc = score(values, s.neutral(competitor))
        ratio = round(tc[-1] / ta[-1], 2)
        assert ta[0] != tc[0]
        yield [
            label,
            len(peaks),
            len(values[0]),
            *ta,
            ka,
            len(ba),
            len(ya),
            hit[5].split("|")[1],
            competitor,
            *tc,
            kc,
            len(bc),
            len(yc),
            ratio,
            *shared_peaks(peaks, label, competitor),
        ]


if __name__ == "__main__":
    records = list(audit(Path(sys.argv[1])))
    assert [(x[0], x[8], x[18]) for x in records] == [
        ("A", 3, 6),
        ("A", 2, 8),
        ("A_oxygen", 2, 10),
    ]
    assert [row[-1] for row in records] == [1, 0, 2]
    s.output(
        "competition",
        "form peaks precursors A_mass A_charge A_ppm A_rank A_intensity "
        "A_cuts A_b A_y alternative_accession alternative_sequence alt_mass alt_charge "
        "alt_ppm alt_rank alt_intensity alt_cuts alt_b alt_y alt_over_A shared_A_cuts "
        "remaining_A_cuts remaining_count",
        records,
    )
