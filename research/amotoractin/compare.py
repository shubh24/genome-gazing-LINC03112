"""Compare A, actin and alternate assignments in motor neuron spectra."""

import json
import sys
from bisect import bisect_left
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "aneuralfractions"))
from fragments import score
from peptides import read, write
from precursor import AC, OX, RES, H, W, forms
from retrieve import source


ACT = "EITALAPSTMK"
A = forms()[5][2]
ISO = 1.00335484


def screen():
    choices = [r for r in read("../aneuralfractions/choices") if r["form"] == "5"]
    seqs = [A, ACT] + sorted(
        {r["accepted_other_sequence"] for r in choices} - {"", ACT}
    )
    return choices, seqs


def masses(s):
    return [RES[x] + ((AC + OX) if s == A and i == 0 else 0) for i, x in enumerate(s)]


def total(s):
    return W + sum(masses(s))


def ions(s, z, cap=2, allow_one=True):
    v = masses(s)
    prefix = 0
    lower = max(1, z - 1) if allow_one else z - 1
    for i, m in enumerate(v[:-1], 1):
        prefix += m
        for part in (prefix, sum(v) + W - prefix):
            for charge in range(1, min(lower, cap) + 1):
                yield i, H + part / charge


def hits(s, z, pairs, cap, allow_one):
    vals = [a for a, b in pairs]
    idx = set()
    cuts = set()
    for j, x in ions(s, z, cap, allow_one):
        k = bisect_left(vals, x * (1 - 20e-6))
        if k < len(vals) and vals[k] <= x * (1 + 20e-6) and k not in idx:
            idx.add(k)
            cuts.add(j)
    return len(cuts), sum(pairs[i][1] for i in idx) / sum(r[1] for r in pairs)


def secondary(s, z, peaks, n, high):
    pairs = sorted(sorted(peaks, key=lambda t: -t[1])[:n])
    c, i = hits(s, z, pairs, high, False)
    return c, round(i, 6), int(c >= 5 and c * 5 >= 3 * (len(s) - 1) and i >= 0.15)


def exclusions(s, z, peaks, seqs):
    rivals = sorted(v for t in seqs if s != t for j, v in ions(t, z))
    cuts = set()
    for j, x in ions(s, z):
        i = bisect_left(peaks, x * (1 - 20e-6))
        while i < len(peaks) and peaks[i] <= x * (1 + 20e-6):
            observed = peaks[i]
            k = bisect_left(rivals, observed / (1 + 20e-6))
            if (
                k == len(rivals)
                or rivals[k] < observed / (1 + 20e-6)
                or rivals[k] > observed / (1 - 20e-6)
            ):
                cuts.add(j)
            i += 1
    return len(cuts)


def prior():
    choices, seqs = screen()
    rows = []
    for frac in ("Ly", "Sy", "all"):
        sel = [r for r in choices if frac == "all" or r["fraction"] == frac]
        counts = Counter()
        for r in sel:
            counts[r["accepted_other_sequence"]] += int(r["scans"])
        rows.append(
            [
                frac,
                sum(counts.values()),
                counts[ACT],
                sum(counts.values()) - counts[ACT] - counts[""],
                counts[""],
            ]
        )
    write("full_counts", "fraction scans actin other unassigned", rows)
    write(
        "candidates",
        "sequence acetylated oxidized neutral_Da ppm_vs_A assigned_lysate assigned_synaptic",
        [
            [
                s,
                int(s == A),
                int(s == A),
                round(total(s), 9),
                round((total(s) / total(A) - 1) * 1e6, 6),
                *[
                    sum(
                        int(r["scans"])
                        for r in choices
                        if r["fraction"] == f and r["accepted_other_sequence"] == s
                    )
                    for f in ("Ly", "Sy")
                ],
            ]
            for s in seqs
        ],
    )
    old = [
        r
        for r in read("../aneuralfractions/scores")
        if r["form"] == "5" and r["min_pct"] == "1"
    ]
    assert len(old) == 73
    original = [
        r
        for r in read("../aneuralfractions/spectra")
        if r["accepted_other_sequence"] == ACT
    ]
    assert {r["index"] for r in old if r["role"] == "alternate"} == {
        r["index"] for r in original
    }
    write(
        "earlier",
        "fraction assignment scans A_pass actin_pass",
        [
            [
                f,
                role,
                len(sub),
                sum(int(r["passed"]) for r in sub),
                sum(int(r["other_passed"]) for r in sub) if role == "actin" else "",
            ]
            for f in ("Ly", "Sy")
            for role in ("actin", "unassigned")
            for sub in [
                [
                    r
                    for r in old
                    if r["fraction"] == f
                    and r["role"] == ("alternate" if role == "actin" else "unassigned")
                ]
            ]
        ],
    )
    return old


def run(p):
    old = prior()
    obj = json.loads((p / "scans.json").read_text())
    records = obj["hits"]
    selected = obj["selected"]
    write(
        "coverage",
        "runs lines scans usable blocks sha256_compressed sha256_scan_rows",
        [obj["coverage"]],
    )
    counts = []
    for f in ("Ly", "Sy", "all"):
        for k in ("actin", "other", "unassigned", "all"):
            chosen = [
                r
                for r in records
                if (f == "all" or r["label"].endswith(f))
                and (k == "all" or r["status"] == k)
            ]
            counts.append(
                [
                    f,
                    k,
                    len(chosen),
                    len({r["file"] for r in chosen}),
                    len({r["label"][:-3] for r in chosen}),
                    sum(r.get("pilot", True) for r in chosen),
                ]
            )
    write("distribution", "fraction assignment scans runs lines first12", counts)
    assign = Counter(
        (r["label"][-2:], r["z"], r["observed"], r["mod"]) for r in records
    )
    write(
        "assignments",
        "fraction charge assigned_sequence modifications scans",
        [[*k, n] for k, n in sorted(assign.items())],
    )
    if obj["coverage"][0] == 48:
        exp = Counter(
            {
                (r["fraction"], int(r["charge"]), r["accepted_other_sequence"]): int(
                    r["scans"]
                )
                for r in screen()[0]
            }
        )
        assert Counter((r["label"][-2:], r["z"], r["observed"]) for r in records) == exp
    rows = []
    sources = []
    choices, seqs = screen()
    for i, r in enumerate(selected):
        path, usi = source(p, r)
        z = r["z"]
        f = r["label"][-2:]
        group = "first12" if r.get("pilot", True) else "extension"
        base = [i + 1, group, f, r["status"], r["observed"], z, round(r["ppm"], 5)]
        if not path.is_file():
            sources.append([*base, 0, "", "", "", "", "", ""])
            continue
        data = path.read_bytes()
        rec = json.loads(data)[0]
        assert rec["status"] == "READABLE" and rec["usi"] == usi
        meta = {k["name"]: k.get("value") for k in rec["attributes"]}
        source_z = int(meta.get("charge state") or 0)
        delta = float(meta["selected ion m/z"]) - H - r["m"] / z
        agree = int(
            z == source_z
            and min(abs(delta - ISO * k / z) for k in range(-2, 3)) <= 0.025
        )
        peaks = list(zip(rec["mzs"], rec["intensities"]))
        cutoff = 0.01 * max(rec["intensities"])
        strongest = sorted(v for v, w in peaks if w >= cutoff)
        matches = [
            v
            for v in old
            if v["fraction"] == f
            and v["table_charge"] == str(z)
            and float(v["ppm"]) == round(r["ppm"], 5)
            and float(v["source_minus_table_mz"]) == round(delta, 6)
            and len(strongest) == int(v["peaks"])
        ]
        assert len(matches) <= 1
        if r["status"] == "unassigned":
            assert matches
        index = matches[0]["index"] if matches else ""
        sources.append(
            [
                *base,
                1,
                source_z,
                round(delta, 6),
                agree,
                index,
                len(data),
                sha256(data).hexdigest(),
            ]
        )
        for s in seqs:
            n, b, ns, best, passed = score(s, int(s == A), int(s == A), z, strongest)
            unique = exclusions(s, z, strongest, seqs)
            if matches and s == A:
                assert b == int(matches[0]["matched"]) and passed == int(
                    matches[0]["passed"]
                )
            err = (r["m"] / total(s) - 1) * 1e6
            rows.append(
                [
                    i + 1,
                    s,
                    round(err, 6),
                    int(abs(err) <= 5),
                    n,
                    b,
                    best,
                    passed,
                    unique,
                    *secondary(s, z, peaks, 50, 2),
                    *secondary(s, z, peaks, 100, 6),
                ]
            )
    write(
        "sources",
        "number subset fraction assignment accepted_sequence charge ppm_A available instrument_charge delta_mz agreement E106_index bytes sha256",
        sources,
    )
    write(
        "scores",
        "number sequence error_ppm within_5 bonds matched shuffle_best passed different_bonds cuts50 intensity50 pass50 cuts100 intensity100 pass100",
        rows,
    )
    write(
        "summary",
        "subset assignment spectra metadata_ok earlier A_pass actin_pass other_pass A_top50 actin_top50 A_top100 actin_top100 assigned_pass assigned_top50 assigned_top100",
        summarize(read("sources"), read("scores")),
    )

    write(
        "repeats",
        "subset assignment candidate criterion scans mass_groups runs lines",
        combined(read("sources"), read("scores"), selected),
    )


def combined(sources, scores, selected):
    byscan = defaultdict(dict)
    for v in scores:
        byscan[v["number"]][v["sequence"]] = v
    for subset in ("first12", "extension", "all"):
        for status in ("actin", "other", "unassigned", "all"):
            valid = [
                r
                for r in sources
                if r["available"] == "1"
                and (r["subset"] == subset or subset == "all")
                and (r["assignment"] == status or status == "all")
            ]
            for seq in ("any", A, ACT, "ELLAVPDNYK", "IMDRFNLPR", "assigned"):
                if seq == "assigned" and status == "unassigned":
                    continue

                def check(r, mode):
                    if seq == "any":
                        return True
                    s = seq if seq != "assigned" else r["accepted_sequence"]
                    if not s:
                        return False
                    v = byscan[r["number"]][s]
                    if v["passed"] != "1":
                        return False
                    if mode == "E106":
                        return True
                    if v["pass50"] != "1" or v["pass100"] != "1":
                        return False
                    if mode == "all_scores":
                        return True
                    return (
                        v["within_5"] == "1"
                        and r["agreement"] == "1"
                        and int(v["different_bonds"]) >= 3
                    )

                for mode in (
                    ["coverage"] if seq == "any" else ["E106", "all_scores", "strict"]
                ):
                    keep = [
                        selected[int(r["number"]) - 1] for r in valid if check(r, mode)
                    ]
                    yield [
                        subset,
                        status,
                        seq,
                        mode,
                        len(keep),
                        len(set((v["file"], v["m"], v["z"]) for v in keep)),
                        len({v["file"] for v in keep}),
                        len({v["label"][:-3] for v in keep}),
                    ]


def summarize(sources, scores):
    d = defaultdict(dict)
    for v in scores:
        d[v["number"]][v["sequence"]] = v
    for subset in ("first12", "extension", "all"):
        for status in ("actin", "other", "unassigned", "all"):
            sel = [
                r
                for r in sources
                if r["available"] == "1"
                and (r["subset"] == subset or subset == "all")
                and (r["assignment"] == status or status == "all")
            ]

            def count(k, which):
                return sum(
                    any(
                        v[k] == "1"
                        for s, v in d[r["number"]].items()
                        if (which == "other" and s not in (ACT, A))
                        or (which == "assigned" and s == r["accepted_sequence"])
                        or s == which
                    )
                    for r in sel
                )

            yield [
                subset,
                status,
                len(sel),
                sum(int(r["agreement"]) for r in sel),
                sum(bool(r["E106_index"]) for r in sel),
                count("passed", A),
                count("passed", ACT),
                count("passed", "other"),
                count("pass50", A),
                count("pass50", ACT),
                count("pass100", A),
                count("pass100", ACT),
                count("passed", "assigned"),
                count("pass50", "assigned"),
                count("pass100", "assigned"),
            ]


if __name__ == "__main__":
    run(Path(sys.argv[1]))
