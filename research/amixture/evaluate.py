"""Use E111 input to measure A evidence even if another peptide scores higher."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import median

from followup import inspect
from model import (
    ISO,
    MSO,
    NAMES,
    SEQ,
    Ion,
    alternatives,
    collision,
    data,
    diagnostic,
    f,
    fit,
    neutral,
    potential,
    shuffles,
    write,
)
from specificity import test

AFF = ("actin", "ELLAVPDNYK", "unassigned")


@dataclass
class Record:
    group: str
    z: int
    strict: bool
    previous: bool
    peaks: list
    main: tuple
    full: tuple
    index: int


def read(work):
    jobs = json.loads((work / "jobs.json").read_text())
    assert len(jobs) == len({(j["key"], j["scan"]) for j in jobs}) == 299
    assert sum(j["e102"] != "" for j in jobs) == 29
    assert Counter(j["class"] for j in jobs) == dict(zip(AFF, [183, 54, 62]))
    with (
        Path(__file__).resolve().parent.parent / "aactin" / "spectra.csv"
    ).open() as fh:
        available = {int(k["index"]) for k in csv.DictReader(fh)}
    assert len(available) == 82
    hashes = hashlib.sha256()
    records = []
    for job in sorted(jobs, key=lambda j: j["index"]):
        path = work / "proxi" / f"{job['index']:03d}.json"
        if job["index"] not in available:
            continue
        raw = path.read_bytes()
        hashes.update(hashlib.sha256(raw).digest())
        (obj,) = json.loads(raw)
        assert obj["usi"] == f"mzspec:PXD027456:{job['key']}:scan:{job['scan']}"
        assert obj["status"] == "READABLE"
        assert len(obj["mzs"]) == len(obj["intensities"]) > 0
        peaks = [
            (m, v)
            for m, v in zip(obj["mzs"], obj["intensities"])
            if m > 0 and v > 0 and math.isfinite(m + v)
        ]
        info = {r["name"]: r.get("value") for r in obj["attributes"]}
        z = job["z"]
        assert z in (1, 2, 3) and abs(job["mass"] / neutral(SEQ["A"], True) - 1) < 5e-6
        dm = (float(info["selected ion m/z"]) - f.PROTON) * z - job["mass"]
        strict = (
            int(info.get("charge state") or 0) == z
            and min(abs(dm - j * ISO) for j in range(-2, 3)) <= 0.025 * z
        )
        records.append(
            Record(
                job["class"],
                z,
                strict,
                job["e102"] != "",
                peaks,
                data(peaks),
                data(peaks, None),
                job["index"],
            )
        )
    write(
        "inputs",
        "project spectra prior_e102 sum_positive_peaks sha256_of_concatenated_record_digests",
        [
            [
                "PXD027456",
                len(records),
                sum(s.previous for s in records),
                sum(len(s.peaks) for s in records),
                hashes.hexdigest(),
            ]
        ],
    )
    write(
        "coverage",
        "assignment z spectra strict e102 e102_strict",
        [
            [
                name,
                z,
                len(v),
                sum(r.strict for r in v),
                sum(r.previous for r in v),
                sum(r.previous and r.strict for r in v),
            ]
            for name in AFF
            for z in [1, 2, 3]
            if (v := [r for r in records if r.group == name and r.z == z])
        ],
    )
    return records


def masks():
    rows = []
    for z in [1, 2, 3]:
        for target, seq in SEQ.items():
            for loss in [False, True] if target == "A" else [False]:
                for ion, mask in potential(seq, target, z, z, loss):
                    rows.append(
                        [
                            target,
                            z,
                            ion.z,
                            ion.name,
                            ion.cut,
                            f"{ion.mz:.7f}",
                            int(not mask),
                            mask or "-",
                        ]
                    )
    write(
        "masks",
        "target precursor_charge fragment_charge ion cut mz permitted competitors",
        rows,
    )


def precursor(z):
    mass = neutral(SEQ["A"], True) - MSO
    mz = f.mz(mass, z)
    assert not collision(mz, alternatives("A", z))
    return [Ion(mz, 0, "p", "precursor-CH3SOH", z)]


def key(hit):
    return (hit.cuts, hit.fraction)


def stats(hits):
    best = max(hits, key=key)
    strongest = max(hits, key=lambda h: h.height)
    return [
        len(hits),
        sum(h.cuts > 0 for h in hits),
        sum(h.cuts >= 2 for h in hits),
        sum(h.cuts >= 3 for h in hits),
        sum(h.both for h in hits),
        sum(h.flag for h in hits),
        sum(h.cuts for h in hits),
        best.cuts,
        round(best.fraction, 7),
        round(best.height, 7),
        ",".join(f"{name}+{charge}" for name, charge, cut in best.ions) or "-",
        round(strongest.height, 7),
        strongest.rank,
        strongest.strongest or "-",
    ]


def analysis(records):
    rows = []
    ioncounts = []
    counts_by_charge = Counter()
    joint = []
    for mode, top, multiple in [
        ("primary", True, False),
        ("cross_charge", True, True),
        ("all_peaks", False, True),
    ]:
        hits = defaultdict(list)
        for r in records:
            peaks = r.main if top else r.full
            extent = r.z if multiple else 1
            for dest, seq in SEQ.items():
                hits[dest].append(fit(peaks, diagnostic(seq, dest, r.z, extent)))
            hits["loss"].append(
                fit(peaks, diagnostic(SEQ["A"], "A", r.z, extent, True))
            )
            hits["precursor_loss"].append(fit(peaks, precursor(r.z)))
        for r, a in zip(records, hits["A"]):
            counts_by_charge[
                mode, r.group, r.z, int(r.strict), a.cuts, a.both, a.flag
            ] += 1
        for subset in ("strict", "all"):
            for group in ("all", *AFF):
                eligible = [
                    i
                    for i, r in enumerate(records)
                    if (subset == "all" or r.strict) and group in ("all", r.group)
                ]
                if not eligible:
                    continue
                for target, scores in hits.items():
                    selected = [scores[i] for i in eligible]
                    rows.append([mode, subset, group, target, *stats(selected)])
                    if target in ("A", "loss"):
                        counts = defaultdict(list)
                        for h in selected:
                            for name, z, cut in h.ions:
                                counts[name, z, cut].append(h)
                        for (name, z, cut), hs in sorted(counts.items()):
                            ioncounts.append(
                                [
                                    mode,
                                    subset,
                                    group,
                                    target,
                                    name,
                                    z,
                                    cut,
                                    len(hs),
                                    sum(h.cuts >= 2 for h in hs),
                                    sum(h.flag for h in hs),
                                ]
                            )
                check = Counter()
                for i in eligible:
                    main, act, ell, loss, prec = (
                        hits[k][i] for k in (*NAMES, "loss", "precursor_loss")
                    )
                    check.update(
                        {
                            "actin": act.flag,
                            "other": ell.flag,
                            "both": act.flag and ell.flag,
                            "A_with_competitor": main.flag and (act.flag or ell.flag),
                            "A_one_with_competitor": main.cuts > 0
                            and (act.flag or ell.flag),
                            "at_least_two_losses": loss.cuts >= 2,
                            "precursor_loss": prec.cuts > 0,
                            "two_losses_plus_primary": loss.cuts >= 2 and main.flag,
                            "same_b_pair": int(
                                bool(
                                    {c for n, z, c in loss.ions}
                                    & {c for n, z, c in main.ions if n.startswith("b")}
                                )
                            ),
                        }
                    )
                joint.append([mode, subset, group, len(eligible), *check.values()])
    write(
        "cut_counts",
        "mode assignment z strict cuts both_series flag spectra",
        [[*k, n] for k, n in sorted(counts_by_charge.items())],
    )
    write(
        "residuals",
        "mode subset assignment target spectra any_cut two_plus three_plus both_series flags total_cuts max_cuts best_fraction best_relative_height best_ions strongest_relative_height strongest_rank strongest_ion",
        rows,
    )
    write(
        "ions",
        "mode subset assignment target ion charge cut spectra two_cuts_or_more flags",
        ioncounts,
    )
    write(
        "joint",
        "mode subset assignment spectra actin other both A_with_competitor A_one_with_competitor at_least_two_losses precursor_loss two_losses_plus_primary same_b_pair",
        joint,
    )


def metrics(v):
    highest = max(v, key=key)
    cuts = Counter(c for h in v for c in {i[2] for i in h.ions})
    return [
        highest.cuts + highest.fraction,
        sum(h.flag for h in v),
        sum(h.cuts for h in v),
        sum(h.cuts >= 2 for h in v),
        max(cuts.values(), default=0),
    ]


def decoys(records):
    allrows = []
    distributions = []
    labels = [
        "max_cuts_plus_fraction",
        "flags",
        "sum_cuts",
        "spectra_two_plus",
        "most_repeated_cut",
    ]
    for mode, multiple, top in [("primary", False, True), ("all_peaks", True, False)]:
        for loss in (False, True):
            dest = "loss" if loss else "A"
            result = {"strict": [], "all": []}
            for seq in [SEQ["A"], *shuffles()]:
                raw = [
                    fit(
                        r.main if top else r.full,
                        diagnostic(seq, "A", r.z, r.z if multiple else 1, loss),
                    )
                    for r in records
                ]
                n_ions = len(diagnostic(seq, "A", 2, 2 if multiple else 1, loss))
                for subset in ("strict", "all"):
                    val = metrics(
                        [h for h, r in zip(raw, records) if subset == "all" or r.strict]
                    )
                    result[subset].append((n_ions, val))
                    if subset == "strict" and mode == "primary":
                        distributions.append(
                            [dest, seq, n_ions, round(val[0], 9), *val[1:]]
                        )
            for subset, values in result.items():
                n, observed = values[0]
                for stratum in ("all", "same_ion_count"):
                    null = [
                        x for size, x in values[1:] if stratum == "all" or size == n
                    ]
                    if not null:
                        continue
                    for j, k in enumerate(labels):
                        if loss and k == "flags":
                            continue
                        sample = [a[j] for a in null]
                        greater = sum(t >= observed[j] for t in sample)
                        allrows.append(
                            [
                                mode,
                                subset,
                                dest,
                                stratum,
                                k,
                                n,
                                round(observed[j], 9),
                                len(null),
                                round(median(sample), 9),
                                round(max(sample), 9),
                                greater,
                                round((1 + greater) / (1 + len(null)), 5),
                            ]
                        )
    write(
        "comparison",
        "mode subset target comparison metric ions_z2 observed shuffles median maximum at_least_observed fraction_plus_one",
        allrows,
    )
    write("shuffles", "target sequence ions_z2 " + " ".join(labels), distributions)


# Eight different cuts, from both ends. Deliberately unequal heights and small offsets.
SPIKES = [
    ("y2", 1.0, 3),
    ("b3", 0.85, -4),
    ("y4", 0.75, 7),
    ("b5", 0.65, -3),
    ("y3", 0.55, 4),
    ("b2", 0.45, -6),
    ("y9", 0.35, 2),
    ("b4", 0.25, 5),
]


def injected(r, scale):
    ions = {i.name: i for i in diagnostic(SEQ["A"], "A", r.z, 1)}
    artificial = (
        [
            (ions[name].mz * (1 + ppm * 1e-6), r.main[2] * scale * height)
            for name, height, ppm in SPIKES
        ]
        if scale
        else []
    )
    return fit(data(r.peaks + artificial), ions.values())


def synthetic(records):
    results = []
    for subset in ("strict", "all"):
        for label in ("all", *AFF):
            group = [
                r
                for r in records
                if (r.strict or subset == "all") and label in (r.group, "all")
            ]
            for ratio in (0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2):
                hs = [injected(r, ratio) for r in group]
                results.append(
                    [
                        subset,
                        label,
                        ratio,
                        len(hs),
                        sum(h.flag for h in hs),
                        sum(h.cuts >= 3 and h.both for h in hs),
                        median(h.cuts for h in hs),
                    ]
                )
    write(
        "added", "subset assignment scale n flags three_plus_both median_cuts", results
    )
    write("spikes", "ion relative_height ppm", SPIKES)


def blend(records):
    # The top 100 of a concatenation can only include peaks in the top 100 of either input.
    pools = {
        s: [
            [(m, v / r.main[2]) for m, v, _ in r.main[0]]
            for r in records
            if r.strict and r.group == s and r.z == 2
        ]
        for s in AFF[:2]
    }
    results = []
    for major, minor in [("actin", "ELLAVPDNYK"), ("ELLAVPDNYK", "actin")]:
        primary = diagnostic(SEQ[major], major, 2, 1)
        secondary = diagnostic(SEQ[minor], minor, 2, 1)
        challenge = diagnostic(SEQ["A"], "A", 2, 1)
        for scale in (0.02, 0.1, 0.5):
            counts = Counter()
            for a in pools[major]:
                for b in pools[minor]:
                    peaks = data(a + [(m, v * scale) for m, v in b])
                    x = fit(peaks, primary).flag
                    y = fit(peaks, secondary).flag
                    counts.update(
                        {
                            "pairs": 1,
                            "major": x,
                            "minor": y,
                            "both": x and y,
                            "A": fit(peaks, challenge).flag,
                        }
                    )
            results.append(
                [
                    major,
                    minor,
                    scale,
                    len(pools[major]),
                    len(pools[minor]),
                    *counts.values(),
                ]
            )
    write(
        "blend",
        "main added scale n_main n_added pairs main_flag added_flag both_flags A_flags",
        results,
    )


if __name__ == "__main__":
    source = read(Path(sys.argv[1]))
    masks()
    analysis(source)
    test(source)
    inspect(source)
    synthetic(source)
    decoys(source)
    blend(source)
