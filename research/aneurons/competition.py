"""Check the highest-scoring A, extension and pTUNAR candidates against human peptides."""

import csv
import gzip
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

from model import ACETYL, ISOTOPE, MASS, PROTON, WATER, digest, score, write

UNIPROT = "4d15a4f2c5ed0eba1fa20b82ed4dcbcb7891510ff22bb874cbf51204311e1ece"


def records(fasta, reviewed):
    for item in re.split("^>", fasta, flags=re.MULTILINE)[1:]:
        header, *lines = item.splitlines()
        seq = "".join(lines).strip().rstrip("*")
        if reviewed:
            header = header.split("|")[1]
        yield header, seq


def compatible_forms(seq, lo, hi, bins, allow_free=False):
    # Trypsin/P, 0 to 2 skipped cuts. Include forms with and without the initiating methionine.
    ends = [0] + [m.end() for m in re.finditer("[KR]", seq)]
    if ends[-1] != len(seq):
        ends.append(len(seq))
    if seq.startswith("M"):
        starts = [(0, True, 1)]
    else:
        starts = []
    for i, start in enumerate(ends[:-1]):
        if start == 0:
            starts.append((i, True, start))
        else:
            starts = [(i, False, start)]
        for _, true_start, begin in starts:
            for end in ends[i + 1 : i + 4]:
                if end - begin > 45:
                    break
                if end - begin < 7:
                    continue
                s = seq[begin:end]
                try:
                    mass = sum(map(MASS.__getitem__, s)) + WATER
                except KeyError:
                    continue
                if mass < lo or mass > hi + 57.021464 * s.count("C"):
                    continue
                for test in (
                    (s, s.replace("C", "c")) if allow_free and "C" in s else (s,)
                ):
                    shift = 57.021464 * test.count("c")
                    yield from modify(test, mass - shift, true_start, bins)


def modify(s, mass, true_start, bins):
    for ac in range(1 + int(true_start)):
        calc = mass + ac * ACETYL
        if int(calc) in bins:
            yield s, ac, calc
        if int(calc + 15.994915) in bins:
            for k, x in enumerate(s):
                if x == "M":
                    yield s[:k] + "m" + s[k + 1 :], ac, calc + 15.994915


def compare(work, ref, group, allow_free=False):
    MASS["c"] = 103.009185
    review = ".cys_review.json" if allow_free else ".review.json"
    output = ".cys_competition.json" if allow_free else ".competition.json"
    ra = work / (group + "_reference_ORFs.fa")
    with open("../aneural/sources.csv") as f:
        refhash = {r["file"]: r["sha256"] for r in csv.DictReader(f)}
    assert digest(ra) == refhash[ra.name] and digest(ref) == UNIPROT
    candidates = json.loads((work / (group + review)).read_text())
    if not candidates:
        return []
    bins = defaultdict(list)
    for i, q in enumerate(candidates):
        q["peaks"] = [tuple(t) for t in q["peaks"]]
        for iso in (0, 1, 2):
            m = (q["mz"] - PROTON) * q["charge"] - iso * ISOTOPE
            for j in range(int(m * 0.99997), int(m * 1.00003) + 1):
                bins[j].append((i, m, iso))
    lo = min(bins) - 59
    hi = max(bins) + 1
    options = defaultdict(dict)
    with gzip.open(ref, "rt") as f:
        both = [(f.read(), True), (ra.read_text(), False)]
    for content, reviewed in both:
        n = 0
        for key, seq in records(content, reviewed):
            n += 1
            for s, ac, mass in compatible_forms(seq, lo, hi, bins, allow_free):
                for i, m, iso in bins[int(mass)]:
                    error = (m / mass - 1) * 1e6
                    if abs(error) > 20:
                        continue
                    q = candidates[i]
                    if (
                        s.replace("I", "L") == q["seq"].replace("I", "L")
                        and ac == q["ac"]
                    ):
                        continue
                    if (s, ac) in options[i]:
                        continue
                    v = score(s, ac, q["charge"], q["peaks"])
                    options[i][s, ac] = (
                        v.score,
                        key,
                        s,
                        ac,
                        iso,
                        round(error, 4),
                        v.cuts,
                        round(v.fraction, 5),
                    )
        if reviewed:
            assert n == 42545
        else:
            assert (
                n
                == {"NGN2": 84450, "prenatal_cortex": 98410, "adult_cortex": 53326}[
                    group
                ]
            )
    out = []
    for i, q in enumerate(candidates):
        winner = max(options[i].values(), default=None)
        fields = (
            [round(winner[0], 5), *winner[1:], int(winner[0] >= q["score"])]
            if winner
            else [""] * 9
        )
        out.append(
            [
                group,
                q["seq"] if allow_free else q["label"],
                q["file"],
                q["scan"],
                round(q["score"], 5),
                len(options[i]),
                *fields,
            ]
        )
    (work / (group + output)).write_text(json.dumps(out))
    return out


def main(work, ref, groups, allow_free=False):
    records = []
    for group in groups:
        records.extend(compare(work, ref, group, allow_free))
    write(
        "cys_competition" if allow_free else "competition",
        "group target file scan query_score alternative_forms best_score best_source best_sequence acetyl isotope ppm cuts fraction_top50 alternate_at_least_equal",
        records,
    )


if __name__ == "__main__":
    free = "--cys" in sys.argv
    if free:
        sys.argv.remove("--cys")
    main(
        Path(sys.argv[1]),
        Path(sys.argv[2]),
        sys.argv[3:] or ["NGN2", "prenatal_cortex", "adult_cortex"],
        free,
    )
