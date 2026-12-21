"""Summarize Sage first-ranked matches. Store counts and candidate calls."""

import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from prepare import HERE, inputs


def il(x):
    return x.replace("I", "L")


def put(file, rows, header):
    with (HERE / file).open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def records(work):
    seqs = {}
    for row in (work / "proteins.fa").read_text().splitlines():
        if row.startswith(">"):
            key = row[1:].split()[0]
            if key.startswith("sp|"):
                key = key.split("|")[1]
            assert key not in seqs
            seqs[key] = ""
        else:
            seqs[key] += il(row.strip())
    assert len(seqs) == 20417
    return seqs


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
    )
)


def peak(s):
    return max(sum(KD[x] for x in s[i : i + 19]) for i in range(len(s) - 18))


def summary(work, groups):
    db = records(work)
    with (HERE / "../amembrane/controls.csv").open() as f:
        controls = {r["accession"]: r for r in csv.DictReader(f)}
    assert len(controls) == 151 and controls.keys() <= db.keys()
    short = {k for k, r in controls.items() if r["category"] != "soluble"}
    p7 = defaultdict(set)
    for key in controls:
        s = db[key]
        for i in range(len(s) - 6):
            p7[s[i : i + 7]].add(key)
    # Accept control peptides only if their sequence matches one protein.
    table, hits, candidates = [], [], []
    tags = inputs()
    reference = tags["LINC_A"]
    water = []
    for group in groups:
        stats = defaultdict(Counter)
        kept = defaultdict(Counter)
        with (work / group / "results.sage.tsv").open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                assert r["rank"] == "1"
                sample = Path(r["filename"]).stem
                pep = re.sub("[^A-Z]", "", r["peptide"])
                score = float(r["spectrum_q"])
                pq = float(r["peptide_q"])
                positive = r["label"] == "1"
                passed = positive and score <= 0.01 and pq <= 0.01
                for s in (sample, "pooled"):
                    stats[s]["rank_one"] += 1
                    stats[s]["target"] += positive
                    if passed:
                        kept[s][pep] += 1
                        if "C" in pep and int(r["matched_peaks"]) >= 10:
                            stats[s]["C10"] += 1
                if positive:
                    for key in tags:
                        if il(pep) in db[key]:
                            candidates.append(
                                [
                                    group,
                                    sample,
                                    key,
                                    pep,
                                    r["charge"],
                                    r["matched_peaks"],
                                    score,
                                    pq,
                                    int(passed),
                                ]
                            )
                            for s in (sample, "pooled"):
                                stats[s][key + "_calls"] += 1
                                stats[s][key] += int(passed)
        mapped = {}
        for pep in kept["pooled"]:
            seq = il(pep)
            if not any(seq in db[k] for k in p7.get(seq[:7], ())):
                continue
            matches = [k for k, v in db.items() if seq in v]
            if len(matches) == 1:
                mapped[pep] = matches[0]
        for s, st in sorted(stats.items()):
            pc = kept[s]
            support = defaultdict(list)
            for seq in sorted(pc):
                if seq in mapped:
                    support[mapped[seq]].append(seq)
            on = short & support.keys()
            long = [p for p in pc if len(p) >= 19 and set(p) <= KD.keys()]
            peaks = [peak(p) for p in long]
            high = [peak(p.replace("L", "I")) for p in long]
            water.append(
                [
                    group,
                    s,
                    len(pc),
                    len(long),
                    max(peaks),
                    peak(reference),
                    sum(x >= peak(reference) for x in peaks),
                    max(high),
                    peak(il(reference)),
                    sum(x >= peak(il(reference)) for x in high),
                ]
            )
            table.append(
                [
                    group,
                    s,
                    st["rank_one"],
                    st["target"],
                    sum(pc.values()),
                    len(pc),
                    sum(n for p, n in pc.items() if "C" in p),
                    sum("C" in p for p in pc),
                    st["C10"],
                    pc["LLCGLLAER"],
                    *[st[t + "_calls"] for t in tags],
                    *[st[t] for t in tags],
                    len(on),
                    sum(len(db[k]) <= 60 for k in on),
                    sum(len(db[k]) <= 42 for k in on),
                ]
            )
            for key in sorted(support):
                pieces = support[key]
                c = controls[key]
                hits.append(
                    [
                        group,
                        s,
                        key,
                        c["gene"],
                        len(db[key]),
                        c["category"],
                        len(set(map(il, pieces))),
                        sum(pc[p] for p in pieces),
                        " ".join(pieces),
                    ]
                )
    put(
        "water.csv",
        water,
        "search run sequences eligible max_KD19 A_KD19 at_A max_as_I A_as_L could_reach_A",
    )
    put(
        "counts.csv",
        table,
        "search run rank_one targets kept sequences C_spectra C_sequences C_10peaks MIF_loop A_top B_top long_top A_pass B_pass long_pass membrane membrane_le60 membrane_le42",
    )
    put(
        "controls.csv",
        hits,
        "search run accession gene length category unique_IL_sequences spectra observed_sequences",
    )
    put(
        "candidates.csv",
        sorted(candidates),
        "search run target sequence charge peaks spectrum_q peptide_q kept",
    )


if __name__ == "__main__":
    summary(Path(sys.argv[1]), sys.argv[2:])
