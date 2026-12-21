"""Check how many A ions also fit additional human proteins from E115."""

import csv
import sys
from functools import lru_cache

from model import (
    H2O,
    ROOT,
    SEQ,
    Ion,
    collision,
    diagnostic,
    f,
    fit,
    masked_peaks,
    write,
)

sys.path.insert(0, str(ROOT.parent / "atwins"))
from twins import CAM, RES

sys.path.pop(0)
MASSES = {
    aa: f.mass(atoms) + (f.mass(CAM) if aa == "C" else 0) for aa, atoms in RES.items()
}


@lru_cache(None)
def sequences(scope):
    with (ROOT.parent / "atwins" / "candidates.csv").open() as file:
        result = {
            row["sequence"]
            for row in csv.DictReader(file)
            if row["condition"] == "study"
            and row["target"] == "A_AcOx"
            and row["eligible"] == "1"
            and (scope == "near" or row["exact"] == "1")
        }
    assert len(result) == (85 if scope == "near" else 10)
    return sorted(result | {SEQ["actin"], SEQ["ELLAVPDNYK"]})


def extra_ions(s, z):
    full = sum(MASSES[ch] for ch in s) + H2O
    for q in range(1, z + 1):
        yield Ion(f.mz(full, q), 0, "p", "pre", q)
        left = 0.0
        for i, ch in enumerate(s[:-1], 1):
            left += MASSES[ch]
            yield Ion(f.mz(left, q), i, "b", "b" + str(i), q)
            yield Ion(f.mz(full - left, q), i, "y", "y" + str(len(s) - i), q)


@lru_cache(None)
def extra_mask(scope, z):
    return sorted(
        x
        for s in sequences(scope)
        for x in masked_peaks(list(extra_ions(s, z)), False, s)
    )


@lru_cache(None)
def remaining(scope, z, n, loss):
    masks = extra_mask(scope, z)
    return tuple(
        ion
        for ion in diagnostic(SEQ["A"], "A", z, n, loss)
        if not collision(ion.mz, masks)
    )


def test(records):
    theoretical = []
    counts = []
    for scope in ("exact_plus_other", "near"):
        for loss in (False, True):
            for z in (1, 2, 3):
                candidates = remaining(scope, z, 1, loss)
                theoretical.append(
                    [
                        scope,
                        len(sequences(scope)),
                        z,
                        int(loss),
                        len(candidates),
                        len({i.cut for i in candidates}),
                        " ".join(i.name for i in candidates) or "-",
                    ]
                )
            for subset in ("strict", "all"):
                for mode in ("primary", "cross_charge", "all_peaks"):
                    values = [
                        fit(
                            r.main if mode != "all_peaks" else r.full,
                            remaining(
                                scope, r.z, 1 if mode == "primary" else r.z, loss
                            ),
                        )
                        for r in records
                        if subset == "all" or r.strict
                    ]
                    counts.append(
                        [
                            scope,
                            subset,
                            mode,
                            int(loss),
                            len(values),
                            sum(h.cuts >= 1 for h in values),
                            sum(h.cuts >= 2 for h in values),
                            max(h.cuts for h in values),
                            sum(h.flag for h in values),
                        ]
                    )
    write(
        "specific_ions",
        "mask competitors z loss permitted_ions permitted_cuts ions",
        theoretical,
    )
    write(
        "specific_counts",
        "mask subset mode loss spectra any_match two_plus max_cuts flags",
        counts,
    )
