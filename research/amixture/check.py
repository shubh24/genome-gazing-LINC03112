"""Offline checks of masks, artificial signal recovery and retained aggregate results."""

import csv
import hashlib
from statistics import median

from evaluate import Record, injected
from model import ROOT, SEQ, data, diagnostic, fit, ions, shuffles
from specificity import remaining


def rows(name, **criteria):
    with (ROOT / (name + ".csv")).open() as stream:
        return [
            r
            for r in csv.DictReader(stream)
            if all(r[k] == str(v) for k, v in criteria.items())
        ]


def one(name, **criteria):
    (r,) = rows(name, **criteria)
    return r


def total(records, key):
    return sum(int(r[key]) for r in records)


def masks():
    for z in [1, 2, 3]:
        main = diagnostic(SEQ["A"], "A", z, 1)
        assert len(main) == 15
        assert {i.name for i in ions(SEQ["A"], True, 1)} - {i.name for i in main} == {
            "y1",
            "b9",
            "b6",
        }
        assert len(diagnostic(SEQ["A"], "A", z, 1, True)) == 9
        assert len(remaining("exact_plus_other", z, 1, False)) == 9
        assert {i.name for i in remaining("near", z, 1, False)} == {"b1", "y9"}
        for name in ["actin", "ELLAVPDNYK"]:
            pts = [(i.mz, 10.0) for i in ions(SEQ[name], False, z)]
            base = data(pts)
            r = Record(name, z, True, False, pts, base, base, 0)
            assert not fit(base, main).cuts
            assert fit(base, diagnostic(SEQ[name], name, z, 1)).flag
            assert injected(r, 0.10).flag
    for item in rows("masks"):
        target = item["target"]
        z = int(item["precursor_charge"])
        allowed = diagnostic(SEQ[target], target, z, z, "CH3SOH" in item["ion"])
        present = any(
            x.name == item["ion"] and str(x.z) == item["fragment_charge"]
            for x in allowed
        )
        assert int(item["permitted"]) == int(present)


def counts():
    prior = ROOT.parent / "aactin" / "spectra.csv"
    assert prior.exists()
    if prior.exists():
        with prior.open() as f:
            prev = sorted(csv.DictReader(f), key=lambda r: int(r["index"]))
        assert len(prev) == 82
        digest = hashlib.sha256(
            b"".join(bytes.fromhex(r["sha256"]) for r in prev)
        ).hexdigest()
        assert digest == one("inputs")["sha256_of_concatenated_record_digests"]
        assert total(prev, "agrees") == total(rows("coverage"), "strict")
    assert (
        int(one("inputs")["spectra"]) == total(rows("coverage"), "spectra") == len(prev)
    )
    assert total(rows("coverage"), "e102") == sum(x["e102"] != "" for x in prev)
    expected = {
        name: sum(x["assignment"] == name for x in prev)
        for name in ("actin", "ELLAVPDNYK", "unassigned")
    }
    for name, n in expected.items():
        assert total(rows("coverage", assignment=name), "spectra") == n
    for out in rows("residuals", target="A"):
        subset = out["subset"]
        mask = {} if out["assignment"] == "all" else {"assignment": out["assignment"]}
        strict = {} if subset == "all" else {"strict": "1"}
        cases = rows("cut_counts", mode=out["mode"], **mask, **strict)
        assert total(cases, "spectra") == int(out["spectra"])
        assert max(int(x["cuts"]) for x in cases) == int(out["max_cuts"])
        assert sum(int(x["spectra"]) * int(x["cuts"]) for x in cases) == int(
            out["total_cuts"]
        )
        assert sum(int(x["spectra"]) * int(x["flag"]) for x in cases) == int(
            out["flags"]
        )
        if out["mode"] == "primary":
            blank = one("added", subset=subset, assignment=out["assignment"], scale=0)
            assert int(blank["flags"]) == int(out["flags"])
    for result in rows("blend"):
        n = int(result["n_main"]) * int(result["n_added"])
        assert int(result["pairs"]) == n
        assert (
            0
            <= int(result["both_flags"])
            <= min(int(result["main_flag"]), int(result["added_flag"]))
            <= n
        )
    subset = {int(x["index"]) for x in prev} & {22, 29, 49, 57, 101, 174}
    assert len(rows("separate")) == 3 * len(subset)
    assert {int(x["E114_index"]) for x in rows("separate")} == subset


def chance():
    for k in ("A", "loss"):
        series = rows("shuffles", target=k)
        assert [r["sequence"] for r in series] == [SEQ["A"], *shuffles()]
        assert len({r["sequence"].replace("I", "L") for r in series}) == 500
        for line in rows("comparison", target=k, mode="primary", subset="strict"):
            stat = line["metric"]
            observed = float(series[0][stat])
            assert observed == float(line["observed"])
            values = [
                float(r[stat])
                for r in series[1:]
                if line["comparison"] == "all" or r["ions_z2"] == series[0]["ions_z2"]
            ]
            assert len(values) == int(line["shuffles"])
            assert abs(median(values) - float(line["median"])) < 2e-9
            assert sum(v >= observed for v in values) == int(line["at_least_observed"])


if __name__ == "__main__":
    masks()
    counts()
    chance()
    print(
        "E112 checks passed for the 82 E111 spectra, both controls and 499 shuffled sequences."
    )
