"""Subset chosen from elution times. Extra check after seeing isolated loss peaks."""

import csv

from model import ROOT, SEQ, TOL, alternatives, collision, diagnostic, fit, write
from specificity import extra_ions


def inspect(records):
    with (ROOT.parent / "aretention" / "times.csv").open() as stream:
        timing = {
            int(r["index"]): float(r["aligned_min"])
            for r in csv.DictReader(stream)
            if r["primary"] == "separate"
            and r["group"] == "unassigned"
            and float(r["scan_min"]) <= 170
        }
    assert set(timing) == {22, 29, 49, 57, 101, 174}
    outliers = []
    b8 = []
    for r in records:
        direct = diagnostic(SEQ["A"], "A", r.z, 1)
        losses = diagnostic(SEQ["A"], "A", r.z, 1, True)
        h = fit(r.main, direct)
        l = fit(r.main, losses)
        if r.index in timing:
            assert r.group == "unassigned" and r.z == 2
            for mode, ps, extent in [
                ("primary", r.main, 1),
                ("cross_charge", r.main, r.z),
                ("all_peaks", r.full, r.z),
            ]:
                by = {
                    k: fit(ps, diagnostic(seq, k, r.z, extent))
                    for k, seq in SEQ.items()
                }
                a = by["A"]
                loss = fit(ps, diagnostic(SEQ["A"], "A", r.z, extent, True))
                outliers.append(
                    [
                        r.index,
                        round(timing[r.index], 3),
                        int(r.strict),
                        mode,
                        a.cuts,
                        a.both,
                        round(a.height, 7),
                        a.flag,
                        loss.cuts,
                        by["actin"].cuts,
                        by["ELLAVPDNYK"].cuts,
                        ",".join(f"{name}+{charge}" for name, charge, cut in a.ions)
                        or "-",
                    ]
                )
        if any(i[2] == 8 for i in l.ions):
            (ref,) = [i for i in losses if i.cut == 8]
            pred = list(extra_ions("VDPGFEGVTLK", 1))
            assert any(ion.name == "y8" and abs(ion.mz - ref.mz) < 1e-8 for ion in pred)
            # Exclude the shared peak and other peaks that can come from our two main competitors.
            remaining = [
                i
                for i in pred
                if i.name != "y8" and not collision(i.mz, alternatives("A", r.z))
            ]
            partner = fit(r.main, remaining)
            peak = max(
                [(v, m) for m, v, rank in r.main[0] if abs(m / ref.mz - 1) <= TOL]
            )
            b8.append(
                [
                    r.group,
                    int(r.strict),
                    round((peak[1] / ref.mz - 1) * 1e6, 4),
                    round(peak[0] / r.main[2], 7),
                    h.cuts,
                    h.flag,
                    l.cuts,
                    partner.cuts,
                    partner.flag,
                ]
            )
    write(
        "separate",
        "E114_index aligned_minutes strict mode A_cuts A_both A_relative_height A_flag losses actin_cuts ELLAVPDNYK_cuts A_ions",
        sorted(outliers),
    )
    write(
        "shared_loss",
        "assignment strict ppm relative_height A_cuts A_flag loss_cuts extra_VDPGFEGVTLK_cuts extra_VDPGFEGVTLK_flag",
        sorted(b8),
    )
