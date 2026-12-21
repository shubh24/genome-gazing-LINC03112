"""Post-hoc check for cysteine protection using the same brain and neuronal spectra."""

import gzip
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import analyze
import model
from aneural_source import get_table
from competition import UNIPROT, records
from model import FORMS, MASS, digest, neutral, passes, score, tail, top_peaks, write


def select(ref, book):
    assert digest(ref) == UNIPROT
    panels = get_table(book)
    reported = set.intersection(*panels)
    controls = []
    with gzip.open(ref, "rt") as f:
        human = f.read()
    for key, chain in records(human, True):
        if "-" in key or chain not in reported:
            continue
        for s in re.split("(?<=[KR])", chain):
            if s.count("C") == 1 and 8 <= len(s) <= 15 and "M" not in s:
                controls.append((len(chain), key, s))
    keys = sorted({(n, key) for n, key, s in controls})[:10]
    return [r for r in sorted(controls) if r[:2] in keys]


def search(root, ref, groups):
    book = root / "stable2.xlsx"
    controls = select(ref, book)
    write("cys_controls", "protein_length accession peptide", controls)
    # C is the protected form. Here c denotes a free cysteine.
    MASS["c"] = 103.009185
    forms = {(s, 0): "control" for n, k, s in controls}
    forms.update(
        {
            (s, ac): lab
            for (s, ac), lab in FORMS.items()
            if lab.startswith("A_") and "C" in s
        }
    )
    for (s, ac), name in list(forms.items()):
        forms[s.replace("C", "c"), ac] = name
    model.MASSES = sorted((neutral(*key), key) for key in forms)
    labels = list(dict.fromkeys(forms.values()))
    counts = []
    per_control = []
    passing = []
    for group in groups:
        stats = defaultdict(list)
        review = []
        for mgf in sorted(root.glob(group + "_*.mgf")):
            n = 0
            for scan, mz, z, block in analyze.read_mgf(mgf):
                n += 1
                if not mz or not z:
                    continue
                found = list(model.candidates(mz, z))
                if not found:
                    continue
                peaks = top_peaks(
                    [
                        tuple(map(float, x.split()[:2]))
                        for x in block.splitlines()
                        if x and x[:1].isdigit()
                    ]
                )
                if not peaks:
                    continue
                for (s, ac), iso, ppm in found:
                    kind = forms[s, ac]
                    v = score(s, ac, z, peaks)
                    first = passes(len(s), v)
                    win = False
                    if first:
                        size, higher, p = tail(s, ac, z, peaks, v.score)
                        assert size == 499
                        win = p <= 0.01
                    form = "free" if "c" in s else "protected"
                    stats[kind, form].append((mgf.stem, scan, s, v.cuts, first, win))
                    if win:
                        review.append(
                            {
                                "label": kind,
                                "file": mgf.stem + ".raw",
                                "scan": scan,
                                "seq": s,
                                "ac": ac,
                                "mz": mz,
                                "charge": z,
                                "peaks": peaks,
                                "score": v.score,
                            }
                        )
                        passing.append(
                            [
                                group,
                                mgf.stem,
                                scan,
                                kind,
                                form,
                                s,
                                ac,
                                z,
                                iso,
                                round(ppm, 5),
                                v.cuts,
                                round(v.fraction, 5),
                                higher,
                            ]
                        )
            print(mgf.name, n, flush=True)
        (root / (group + ".cys_review.json")).write_text(json.dumps(review))
        for kind in labels:
            for form in ["protected", "free"]:
                entries = stats[kind, form]
                matches = [r for r in entries if r[-1]]
                counts.append(
                    [
                        group,
                        kind,
                        form,
                        len(entries),
                        max((r[3] for r in entries), default=0),
                        sum(r[-2] for r in entries),
                        len(matches),
                        len({r[2] for r in matches}),
                        len({r[0] for r in matches}),
                    ]
                )
                if kind == "control":
                    for _, key, s in controls:
                        subset = [r for r in entries if r[2].upper() == s]
                        per_control.append(
                            [
                                group,
                                form,
                                key,
                                s,
                                len(subset),
                                sum(r[-2] for r in subset),
                                sum(r[-1] for r in subset),
                            ]
                        )
    write(
        "cys_summary",
        "group target cysteine precursor_pairs max_cuts prefilter shuffle_pass_pairs unique_peptides passing_files",
        counts,
    )
    write(
        "cys_panel",
        "group cysteine protein peptide precursor_pairs prefilter shuffle_pass_pairs",
        per_control,
    )
    write(
        "cys_hits",
        "group file scan target cysteine sequence acetyl charge isotope ppm cuts fraction_top50 shuffles_at_least_as_good",
        passing,
    )


if __name__ == "__main__":
    search(
        Path(sys.argv[1]),
        Path(sys.argv[2]),
        sys.argv[3:] or ["NGN2", "prenatal_cortex", "adult_cortex"],
    )
