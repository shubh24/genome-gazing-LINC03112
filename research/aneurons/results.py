"""Summarize the six NGN2 files. Treat the two tissue groups separately."""

import json
import sys
from collections import defaultdict
from pathlib import Path

from model import FORMS, neutral, tail, write


def rank(r):
    return (-r["score"], abs(r["ppm"]), r["file"], r["scan"])


def hit(r):
    return int(r["first"] and r["tail"] <= 0.01)


def decoy(r):
    n, ge, p = tail(
        r["seq"], r["ac"], r["charge"], list(map(tuple, r["peaks"])), r["score"]
    )
    assert n == 499
    r["tail"] = p
    r["ties"] = ge


def summarize(work, group):
    saved = json.loads((work / (group + ".json")).read_text())
    source = []
    counts = []
    best = []
    tally = []
    sensitivity = []
    review = []
    for name, size, sha, mgf, scans, missing, empty, candidates in saved["checks"]:
        source.append([group, name, size, sha, mgf, scans, missing, empty, candidates])
    bykey = defaultdict(list)
    for r in saved["found"]:
        bykey[r["label"]].append(r)
        if r["first"]:
            decoy(r)
    for lab in dict.fromkeys(FORMS.values()):
        rows = sorted(bykey[lab], key=rank)
        levels = []
        for rule in ("primary", "narrow"):
            sel = [
                r
                for r in rows
                if rule == "primary" or (r["iso"] == 0 and abs(r["ppm"]) <= 10)
            ]
            passed = [r for r in sel if hit(r)]
            cuts = max((r["cuts"] for r in sel), default=0)
            levels.append(
                [
                    len(sel),
                    cuts,
                    sum(r["first"] for r in sel),
                    len(passed),
                    len({(r["file"], r["scan"]) for r in passed}),
                    len({r["file"] for r in passed}),
                ]
            )
        counts.append([group, lab, *levels[0]])
        sensitivity.append([group, lab, *levels[1]])
        for name, *_ in saved["checks"]:
            sel = [r for r in rows if r["file"] == name]
            tally.append(
                [
                    name,
                    lab,
                    len(sel),
                    max((r["cuts"] for r in sel), default=0),
                    sum(r["first"] for r in sel),
                    sum(hit(r) for r in sel),
                ]
            )
        for i, r in enumerate(rows):
            is_A = lab.startswith("A_") or lab == "extension_join" or lab == "pTUNAR"
            if i and not (is_A and hit(r)):
                continue
            if "tail" not in r:
                decoy(r)
            if is_A:
                review.append(r)
            best.append(
                [
                    group,
                    lab,
                    r["file"],
                    r["scan"],
                    r["seq"],
                    r["ac"],
                    r["charge"],
                    r["iso"],
                    f"{r['ppm']:.5f}",
                    r["cuts"],
                    len(r["seq"]) - 1,
                    round(r["fraction"], 5),
                    round(r["score"], 5),
                    r["first"],
                    r["ties"],
                    hit(r),
                    " ".join(map(str, r["b"])),
                    " ".join(map(str, r["y"])),
                ]
            )
    (work / (group + ".review.json")).write_text(json.dumps(review))
    return source, counts, best, tally, sensitivity


def main(work, groups):
    tables = [summarize(work, grp) for grp in groups]
    source, counts, best, tally, narrow = [
        [r for sub in seq for r in sub] for seq in zip(*tables)
    ]
    fields = "group target precursor_pairs max_cuts prefilter shuffle_pass_pairs passing_spectra passing_files"
    write(
        "coverage",
        "group file bytes raw_sha1 mgf_sha256 ms2 missing_charge_or_mz no_fragments candidate_spectra",
        source,
    )
    write("summary", fields, counts)
    write("narrow", fields, narrow)
    write(
        "per_file",
        "file target precursor_pairs max_cuts prefilter shuffle_pass_pairs",
        tally,
    )
    write(
        "best",
        "group target file scan seq acetyl charge isotope ppm cuts possible fraction_top50 score prefilter shuffles_at_least_as_good shuffle_pass b_positions y_positions_from_start",
        best,
    )
    write(
        "targets",
        "target sequence acetyl neutral_mass",
        [[k, s, a, f"{neutral(s, a):.6f}"] for (s, a), k in FORMS.items()],
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2:] or ["NGN2", "prenatal_cortex", "adult_cortex"])
