"""Review published intact protein assignments. Python 3.11+, standard library."""

import csv
import hashlib
import re
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SOURCES = {
    "S1": (
        "mmc1.xlsx",
        "4fc4fa6b63cdfe6fee36be4b3490eccf136748a768698089daa5c88bd8be7cf5",
    ),
    "S2": (
        "mmc2.xlsx",
        "b1af8cc40895915d8b26004f28155aee4ce642d11ca8cb404b6c541a86da98bb",
    ),
}
# Neutral amino acid residue masses in Da. Same values as E046.
MASS = dict(
    zip(
        "ACDEFGHIKLMNPQRSTVWY",
        [
            71.037114,
            103.009185,
            115.026943,
            129.042593,
            147.068414,
            57.021464,
            137.058912,
            113.084064,
            128.094963,
            113.084064,
            131.040485,
            114.042927,
            97.052764,
            128.058578,
            156.101111,
            87.032028,
            101.047679,
            99.068414,
            186.079313,
            163.063329,
        ],
        strict=True,
    )
)
# Kyte and Doolittle scale multiplied by 10, as in E004.
KD = dict(
    zip(
        "ARNDCQEGHILKMFPSTWYV",
        [
            18,
            -45,
            -35,
            -35,
            25,
            -35,
            -35,
            -4,
            -32,
            45,
            38,
            -39,
            19,
            28,
            -16,
            -8,
            -7,
            -9,
            -13,
            42,
        ],
        strict=True,
    )
)
WATER, ACETYL, OXYGEN = 18.010565, 42.010565, 15.994915
PPM = 15
# Read the independent GRCh38 prediction from an existing table.
with (HERE.parent / "kozak/example.csv").open() as f:
    human = next(csv.DictReader(f))
assert human["assembly"] == "hg38"
A = human["predicted_A_with_stop"].removesuffix("*")
assert A == "MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI"
# APP, UniProt P05067, residues 672 through 711 and 713.
AB42 = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
AB40 = AB42[:40]


@dataclass(frozen=True)
class Form:
    gene: str
    accession: str
    category: str
    key: str
    sequence: str
    start: int
    end: int
    mass: float


def parse(text):
    # TopPIC places flanking residues outside the two periods.
    # Remove modification labels before splitting to ignore decimal points.
    cleaned = re.sub(r"\[[^\]]*\]|[()]", "", text)
    _left, s, _right = cleaned.split(".")
    assert s and not set(s) - MASS.keys()
    return s


def rows(root, label):
    file, expected = SOURCES[label]
    p = root / file
    assert hashlib.sha256(p.read_bytes()).hexdigest() == expected
    fields = dict(
        zip(
            "ABCDEFGJ",
            ["Gene", "UniProtAcc", "AnnType", "proteoform_id", "Proteoform", "firstAA", "lastAA", "mass"],
            strict=True,
        )
    )
    forms = {}
    with ZipFile(p) as z:
        sheets = ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")
        assert [s.get("name") for s in sheets] == ["Description", "Data"]
        shared = [
            "".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))
        ]
        with z.open("xl/worksheets/sheet2.xml") as fp:
            for _, row in ET.iterparse(fp):
                if not row.tag.endswith("}row"):
                    continue
                rec = {}
                for c in row.findall("{*}c"):
                    key = c.get("r").rstrip("0123456789")
                    if key not in fields:
                        continue
                    v = c.findtext("{*}v", "")
                    rec[key] = shared[int(v)] if c.get("t") == "s" else v
                if row.get("r") == "1":
                    assert rec == fields
                else:
                    a, b, c, k, seq, first, last, m = (rec[key] for key in fields)
                    form = Form(a, b, c, k, parse(seq), int(first), int(last), float(m))
                    assert form.key not in forms and form.mass > 0
                    assert len(form.sequence) == form.end - form.start + 1
                    forms[k] = form
                row.clear()
    return forms


def neutral(s):
    return sum(MASS[x] for x in s) + WATER


def score(s):
    """Max 19-residue sum in tenths. Divide by 190 to report the mean."""
    if len(s) < 19:
        return None
    vals = [KD[c] for c in s]
    return max(sum(vals[j : j + 19]) for j in range(len(s) - 18))


def mass_cases():
    return [
        ("A", A, 0),
        ("A_acetyl", A, ACETYL),
        ("A_oxygen", A, OXYGEN),
        ("A_acetyl_oxygen", A, ACETYL + OXYGEN),
        ("A_noM", A[1:], 0),
        ("A_noM_acetyl", A[1:], ACETYL),
        ("APP_beta40", AB40, 0),
        ("APP_beta42", AB42, 0),
    ]


def mass_test(forms):
    for label, s, shift in mass_cases():
        m = neutral(s) + shift
        errors = sorted((abs(f.mass - m) * 1e6 / m, k) for k, f in forms.items())
        n = sum(e <= PPM for e, k in errors)
        err, k = errors[0]
        matches = sum(e <= PPM and forms[i].sequence == s for e, i in errors)
        yield [
            label,
            len(s),
            f"{m:.6f}",
            n,
            matches,
            k,
            f"{forms[k].mass:.6f}",
            f"{err:.3f}",
            len(forms[k].sequence),
        ]


def overlap(forms, merge):
    # Retain a boundary separator between sequences.
    def norm(s):
        return s.replace("I", "L") if merge else s

    seq = norm(A)
    data = [norm(r.sequence) for r in forms.values()]
    search = " ".join(data)

    def longest():
        for length in range(len(seq), 0, -1):
            if any(seq[i : i + length] in search for i in range(len(seq) - length + 1)):
                return length
        return 0

    runs = {seq[i : i + 8] for i in range(len(seq) - 7)}
    return [
        sum(s == seq for s in data),
        sum(seq in s and s != seq for s in data),
        sum(seq[:8] in s for s in data),
        sum(seq[-8:] in s for s in data),
        sum(any(t in s for t in runs) for s in data),
        longest(),
    ]


def write(file, header, rows):
    with (HERE / (file + ".csv")).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def main(root):
    s1, s2 = (rows(root, k) for k in SOURCES)
    common = s1.keys() & s2.keys()
    assert all(s1[k] == s2[k] for k in common)
    union = s1 | s2
    groups = {"S1": s1, "S2": s2, "shared": {k: s1[k] for k in common}, "union": union}
    summary = []
    lengths = []
    matches = []
    for name, part in groups.items():
        vals = list(part.values())
        cat = Counter(x.category for x in vals)
        summary.append(
            [
                name,
                len(part),
                len({x.gene for x in vals}),
                len({x.accession for x in vals}),
                len({x.sequence for x in vals}),
                cat["SwissProt"],
                cat["VarSplic"],
                cat["TrEMBL"],
                sum(x.sequence == AB40 for x in vals),
                sum(x.sequence == AB42 for x in vals),
            ]
        )
        for merge in [False, True]:
            matches.append(
                [name, "merge_I_L" if merge else "literal", *overlap(part, merge)]
            )
        for group in ["all", "length42", "30_to_55"]:
            sub = [
                x
                for x in vals
                if group == "all"
                or (group == "length42" and len(x.sequence) == 42)
                or (group == "30_to_55" and 30 <= len(x.sequence) <= 55)
            ]
            scored = [(score(x.sequence), x.key) for x in sub if len(x.sequence) >= 19]
            top, key = max(scored)
            lengths.append(
                [
                    name,
                    group,
                    len(sub),
                    len(scored),
                    sum(a >= score(A) for a, k in scored),
                    f"{top / 190:.4f}",
                    key,
                ]
            )
    write(
        "summary",
        "table forms genes accessions distinct_chains SwissProt VarSplic TrEMBL APP_beta40 APP_beta42",
        summary,
    )
    write(
        "matches",
        "table rule exact contained_in_longer first8 last8 any8 longest",
        matches,
    )
    write(
        "windows",
        "table size forms scorable at_least_A max_KD_mean example_max",
        lengths,
    )
    write(
        "masses",
        "test length expected_Da within_15ppm same_chain_within_15ppm nearest_form nearest_Da absolute_ppm nearest_length",
        mass_test(union),
    )
    # Only forms already named in the summary are shown as checks.
    cases = {r[5] for r in mass_test(union)} | {r[-1] for r in lengths}
    write(
        "controls",
        "form accession sequence first last mass_Da S1 S2",
        (
            [
                x.key,
                x.accession,
                x.sequence,
                x.start,
                x.end,
                f"{x.mass:.6f}",
                int(k in s1),
                int(k in s2),
            ]
            for k, x in sorted(union.items())
            if k in cases
        ),
    )
    print("Checked", len(union), "published form IDs from S1 and S2.")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
