"""E118. Check the rn7 prediction and the assignments in PXD005424."""

import csv
import hashlib
import json
import os
import re
import sys
from collections import Counter
from io import BytesIO
from pathlib import Path
from xml.etree import ElementTree as E
from zipfile import ZipFile

from fetch import BASE, digest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "aintact"))
from review import ACETYL, MASS, OXYGEN, neutral, score
from review import A as human

H = 1.007276467
ISO = 1.00335484
SHIFTS = {"base": 0, "acetyl": ACETYL, "oxygen": OXYGEN, "both": ACETYL + OXYGEN}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(name, header, records):
    with (HERE / (name + ".csv")).open("w", newline="") as f:
        csvout = csv.writer(f, lineterminator="\n")
        csvout.writerow(header.split())
        for row in records:
            assert len(row) == len(header.split()), row
            csvout.writerow(row)


(rat,) = [
    r
    for r in read(HERE.parent / "animalstarts" / "sequences.csv")
    if r["assembly"] == "rn7"
]
A = rat["prediction"][:-1]


def verify(p):
    dna = json.loads((p / "rn7.json").read_text())
    assert (dna["genome"], dna["chrom"], dna["start"], dna["end"]) == (
        "rn7",
        "chr20",
        54422979,
        54423565,
    )
    seq = dna["dna"].upper()
    assert (
        len(seq) == 586
        and hashlib.sha256(seq.encode()).hexdigest() == rat["context_sha256"]
    )
    os.environ.setdefault("WORK", str(p))
    sys.path.insert(0, str(HERE.parent / "animalstarts"))
    from dna import translate

    assert translate(seq[-129:]) == rat["prediction"] == A + "*"
    assert len(A) == 42 and sum(x == y for x, y in zip(A, human)) == 36
    assert digest(p / "Result_files.zip") == "c4145df96613377be907d94e2acf8714387eb514"
    return seq[-129:]


def books(path):
    with ZipFile(path) as archive:
        for name in sorted(archive.namelist()):
            with ZipFile(BytesIO(archive.read(name))) as book:
                text = [
                    "".join(row.itertext())
                    for row in E.fromstring(book.read("xl/sharedStrings.xml"))
                ]
                sheets = [
                    s
                    for s in book.namelist()
                    if re.match("xl/worksheets/sheet[0-9]+.xml$", s)
                ]
                assert len(sheets) == 1
                rows = E.fromstring(book.read(sheets[0])).findall(".//{*}row")
                data = []
                for row in rows:
                    v = {}
                    for c in row:
                        cell = c.findtext("{*}v")
                        if cell:
                            v[c.attrib["r"].rstrip("0123456789")] = (
                                text[int(cell)] if c.get("t") == "s" else cell
                            )
                    if v:
                        data.append(v)
                yield (
                    name.removesuffix(".xlsx"),
                    [
                        {data[0][k]: v for k, v in r.items() if k in data[0]}
                        for r in data[1:]
                    ],
                )


def clean(s):
    return re.sub(r"\([0-9]+\)", "", s)


def canon(s):
    return s.replace("I", "L")


def longest(s):
    for n in range(min(len(s), 42), 0, -1):
        if any(s[i : i + n] in canon(A) for i in range(len(s) - n + 1)):
            return n
    return 0


def targets():
    for k, delta in SHIFTS.items():
        m = neutral(A) + delta
        for z in range(1, 10):
            if 800 <= m / z + H <= 2000:
                yield [k, z, round(m, 6)] + [
                    round((m + i * ISO) / z + H, 7) for i in range(3)
                ]


def assign(p):
    dna = verify(p)
    write(
        "reference",
        "assembly chrom start1 end1 strand coding_plus_stop context_sha256 protein nmatch n_residues KD19",
        [
            [
                "rn7",
                "chr20",
                54423437,
                54423565,
                "+",
                dna,
                rat["context_sha256"],
                A,
                36,
                42,
                round(score(A) / 190, 6),
            ]
        ],
    )
    write("targets", "form charge neutral_da mono first second", targets())
    src = []
    for row in json.loads((p / "PXD005424.json").read_text()):
        f = row["fileName"]
        if f in ("Result_files.zip", "LHi.raw", "PHi-10uL.raw"):
            src.append([f, BASE + f, row["fileSizeBytes"], row["checksum"]])
    write("archive", "file url bytes sha1", src)
    hits = []
    controls = []
    results = []
    detail = []
    for name, data in books(p / "Result_files.zip"):
        groups = {}
        for r in data:
            group = name
            if name == "altprots":
                group = {"LHi": "LHi", "PHi-10uL": "PH", "PC": "PC"}[
                    r["File Name 2"]
                ] + "_alt"
            groups.setdefault(group, []).append(r)
        for group, rows in sorted(groups.items()):
            valid = Counter()
            seqs = set()
            maxcommon = 0
            max19 = -999
            for i, row in enumerate(rows, 1):
                seq = clean(row["Sequence"])
                assert seq and not set(seq) - MASS.keys()
                seqs.add(seq)
                common = longest(canon(seq))
                maxcommon = max(maxcommon, common)
                m = float(row["Observed Mass Da"])
                nm, err = min(
                    [
                        (key, 1e6 * (m / (neutral(A) + shift) - 1))
                        for key, shift in SHIFTS.items()
                    ],
                    key=lambda x: abs(x[1]),
                )
                if seq == A:
                    valid["exact"] += 1
                if common >= 8:
                    valid["eight"] += 1
                if abs(err) <= 15:
                    valid["mass"] += 1
                if common >= 8 or abs(err) <= 15:
                    hits.append(
                        [
                            group,
                            i,
                            common,
                            round(m, 7),
                            nm,
                            round(err, 3),
                            len(seq),
                            row.get("Accession Number", ""),
                        ]
                    )
                if 35 <= len(seq) <= 49:
                    max19 = max(max19, score(seq))
                    valid["len"] += 1
                    if len(seq) == 42:
                        valid["len42"] += 1
                    if score(seq) >= score(A):
                        valid["water"] += 1
                    if group in ("LHi", "PH"):
                        mod = row.get("PTMs", "")
                        first = ACETYL if mod.startswith("N-acetyl-L-") else 0
                        theory = neutral(seq) + first
                        discrepancy = (m / theory - 1) * 1e6
                        good = int(
                            (not mod or (first > 0 and "," not in mod))
                            and abs(discrepancy) <= 15
                            and float(row["E Value"]) < 1e-4
                        )
                        if good:
                            valid["control"] += 1
                        pos = re.search(
                            r"\(#(\d+)\)- .*?\(#(\d+)\)", row["Experiment Comment"]
                        )
                        if good:
                            assert pos
                            controls.append(
                                [
                                    group,
                                    i,
                                    row["Accession Number"],
                                    seq,
                                    len(seq),
                                    round(score(seq) / 190, 6),
                                    int(first > 0),
                                    round(theory, 6),
                                    round(m, 6),
                                    round(discrepancy, 4),
                                    *pos.groups(),
                                ]
                            )
                        detail.append(
                            [
                                group,
                                i,
                                row["Accession Number"],
                                len(seq),
                                round(score(seq) / 190, 6),
                                round(m, 6),
                                round(float(row["E Value"]), 10),
                                int(bool(mod and not first or "," in mod)),
                                round(discrepancy, 4),
                                good,
                            ]
                        )
            results.append(
                [
                    group,
                    len(rows),
                    len(seqs),
                    valid["exact"],
                    valid["eight"],
                    maxcommon,
                    valid["mass"],
                    valid["len"],
                    valid["len42"],
                    round(max19 / 190, 6) if max19 != -999 else "",
                    valid["water"],
                    valid["control"] if group in ("LHi", "PH") else "",
                ]
            )
    write(
        "assignments",
        "group rows distinct_sequences exact_A exact8_IL max_shared_IL observed_mass_matches length35_49 length42 max_KD19_at35_49 at_least_A_KD19_at35_49 useful_controls",
        results,
    )
    write(
        "matches",
        "group row match_length_IL observed_Da closest_target ppm length accession",
        hits,
    )
    write(
        "controls",
        "group row accession sequence length KD19 acetyl mass reported_Da reported_ppm scan_first scan_last",
        controls,
    )
    write(
        "eligibility",
        "group row accession length KD19 observed_Da Evalue unsupported_modifications ppm_base_or_acetyl control",
        detail,
    )
    print(
        len(results), "groups", len(hits), "matches", len(controls), "control entries"
    )


if __name__ == "__main__":
    assign(Path(sys.argv[1]))
