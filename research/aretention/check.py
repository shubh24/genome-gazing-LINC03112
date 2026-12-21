"""E114 checks. No downloads."""
from collections import Counter
from math import inf

from phases import phase

from compare import (
    E102,
    HERE,
    KNOWN,
    UNKNOWN,
    Clock,
    Scan,
    best_window,
    points,
    read,
    support,
)


def rows(file):
    return read(HERE / (file + ".csv"))


def number(r, column):
    return float(r[column]) if r[column] else inf


def validate_counts(prefix):
    times = rows(prefix + "times")
    ids = [int(r["index"]) for r in times]
    assert ids == sorted(set(ids))
    assert all(abs(float(r["ppm"])) <= 5.000001 for r in times)
    unknown = [r for r in times if r["group"] == UNKNOWN]
    controls = rows(prefix + "controls")
    proximity = rows(prefix + "proximity")
    windows = rows(prefix + "windows")
    for row in proximity:
        label = row["rule"]
        t = float(row["T_min"])

        def local(r):
            return min(number(r, "local_actin_min"), number(r, "local_other_min"))

        def aligned(r):
            return [number(r, k) for k in ("aligned_actin_min", "aligned_other_min")]

        def category(r):
            a, e = aligned(r)
            if a <= t and e <= t:
                return "both"
            if a <= t:
                return KNOWN[0]
            if e <= t:
                return KNOWN[1]
            return "local_only" if local(r) <= t else "separate"

        categories = Counter(category(r) for r in unknown)
        if label == "primary":
            assert all(category(r) == r["primary"] for r in times)
        assert len(unknown) == int(row["unassigned"])
        assert int(row["no_local"]) == sum(local(r) == inf for r in unknown)
        assert int(row["local_near"]) == sum(local(r) <= t for r in unknown)
        mapping = {
            "local_same_z_near": "local_same_z_min",
            "local_actin": "local_actin_min",
            "local_other": "local_other_min",
        }
        for field, column in mapping.items():
            assert int(row[field]) == sum(number(r, column) <= t for r in unknown)
        for field, name in zip(
            ("aligned_actin_only", "aligned_other_only", "aligned_both", "local_only", "separate"),
            (*KNOWN, "both", "local_only", "separate"),
            strict=True,
        ):
            assert int(row[field]) == categories[name]
        for record in [c for c in controls if c["rule"] == label]:
            group = record["group"]
            own = KNOWN.index(group)
            d = [aligned(r) for r in times if r["group"] == group]
            assert len(d) == int(record["scans"])
            assert sum(q[own] <= t for q in d) == int(record["own_near"])
            assert sum(q[1-own] <= t for q in d) == int(record["other_near"])
            assert sum(q[own] <= t and q[own] < q[1-own] for q in d) == int(
                record["own_closer_near"]
            )
            assert sum(min(q) > t for q in d) == int(record["neither_near"])
        for window in [w for w in windows if w["rule"] == label]:
            z = window["charge"]
            selected = [
                r for r in unknown if category(r) == "separate" and r["charge"] == z
            ]
            assert len(selected) == int(window["separate"])
            indices = window["indices"].split()
            hits = [r for r in selected if r["index"] in indices]
            assert len(hits) == len(indices) == int(window["best_scans"])
            n = int(window["best_runs"])
            assert 0 <= int(window["best_brains"]) <= n <= len(hits)
            assert sum(local(r) < inf for r in hits) == int(window["local_reference_scans"])
            if hits:
                values = [number(r, "aligned_min") for r in hits]
                assert min(values) == float(window["low_min"])
                assert max(values) == float(window["high_min"])
                assert max(values) - min(values) <= 2 * t + 0.000003
            else:
                assert not selected
    return times


def synthetic():
    # The fixed two-minute offset should survive one incorrect anchor.
    ref = Clock([(i, 2) for i in range(30)] + [(30, 200)])
    assert ref.align(15) == 17
    obs = []
    for brain in "ABC":
        for group, time in zip((*KNOWN, UNKNOWN), (10, 20, 30), strict=True):
            obs.append(Scan(brain + "1", 1, 2, group, time, 0, aligned=time))
    # Extra scans from the first brain cannot add a brain to the count.
    obs.append(Scan("A2", 3, 2, UNKNOWN, 30.2, 0, aligned=30.2))
    test = [p for p in points(obs) if p.s.group == UNKNOWN and p.separate(0.5)]
    assert support(best_window(test, 0.5)) == (4, 4, 3)
    test[0].s.z = test[1].s.z = 1
    assert support(best_window(test, 0.5))[2] == 2


def verify_phases(times):
    phases = rows("phases")
    assert len(phases) == 9
    for r in phases:
        scans = [
            q for q in times
            if phase(float(q["scan_min"])) == r["phase"] and q["group"] == r["group"]
        ]
        assert len(scans) == int(r["scans"])
        assert int(r["brains"]) <= int(r["runs"]) <= len(scans)
        if scans:
            actual = [float(q["scan_min"]) for q in scans]
            assert min(actual) == float(r["min_min"])
            assert max(actual) == float(r["max_min"])
    assert [int(r["scans"]) for r in phases] == [142, 54, 17, 0, 0, 0, 41, 0, 45]
    late, = rows("late")
    w, = [r for r in rows("windows") if r["rule"] == "primary" and r["charge"] == "2"]
    assert (w["best_scans"], w["best_runs"], w["best_brains"]) == ("18", "16", "8")
    assert all(phase(float(times[int(i)]["scan_min"])) == "return" for i in w["indices"].split())
    hits = [
        r for r in times if r["group"] == KNOWN[0] and
        float(w["low_min"]) <= float(r["aligned_min"]) <= float(w["high_min"])
    ]
    assert len(hits) == int(late["actin_in_primary_window"]) == 7
    assert len([
        r for r in times if r["group"] == UNKNOWN and
        phase(float(r["scan_min"])) == "return" and number(r, "local_actin_min") <= 200 - 186
    ]) == int(late["scans_same_run"]) == 17
    assert int(late["scans_near_other_brain"]) == 43
    controls, = rows("repeat_controls")
    assert int(controls["both_peptides"]) == int(controls["return_peptides"]) == 50
    assert int(controls["both_pairs"]) == 985 <= int(controls["return_pairs"]) == 1007
    assert int(controls["return_scans_with_earlier"]) == 2888 <= int(controls["return_scans"]) == 2922
    main = [r for r in times if phase(float(r["scan_min"])) == "main" and r["group"] == UNKNOWN]
    apex = {r["index"]: r for r in rows("apex_times")}
    for r in [r for r in rows("main") if r["group"] == UNKNOWN]:
        t = float(r["T_min"])
        assert len(main) == int(r["scans"]) == 17
        assert int(r["separate"]) == 6
        assert int(r["nearby_local"]) == sum(
            min(number(q, "local_actin_min"), number(q, "local_other_min")) <= t
            for q in main
        )
        windows = [w for w in rows("main_windows") if w["T_min"] == r["T_min"]]
        assert [int(w["brains"]) for w in windows] == [2, 2, 1]
        assert [w["indices"] for w in windows] == ["49 57 174", "29 101", "22"]
        for w in windows:
            group = [times[int(i)] for i in w["indices"].split()]
            assert all(q in main and q["charge"] == "2" for q in group)
            assert all(apex[q["index"]]["primary"] == "separate" for q in group)
            for key, lo, hi in [("aligned_min", "low_min", "high_min"), ("ppm", "low_ppm", "high_ppm")]:
                observed = [float(q[key]) for q in group]
                assert min(observed) == float(w[lo]) and max(observed) == float(w[hi])
    assert len(main) == 17


def verify():
    synthetic()
    times = validate_counts("")
    assert len(times) == 299
    basis = read(E102 / "alternatives.csv")
    coded = {KNOWN[0]: "EITALAPSTMK", KNOWN[1]: KNOWN[1], UNKNOWN: "-"}
    expected = {
        (r["assigned_sequence"], r["charge"]): int(r["scans"])
        for r in basis if r["form"] == "18"
    }
    assert Counter((coded[r["group"]], r["charge"]) for r in times) == expected
    by_form = [r for r in read(E102 / "by_form.csv") if r["form"] == "18"]
    for r in by_form:
        here = [q for q in times if q["fraction"] == r["fraction"]]
        assert len(here) == int(r["other"]) + int(r["unassigned"])
        assert sum(q["group"] == UNKNOWN for q in here) == int(r["unassigned"])
    align, = rows("alignment")
    assert int(align["runs"]) == 70 and int(align["min_per_run"]) >= 31
    assert float(align["T_min"]) == max(0.5, float(align["aligned_p95_min"]))
    assert rows("proximity")[0]["T_min"] == align["T_min"]
    controls = rows("offset_control")
    if (HERE / "apex_times.csv").is_file():
        apex = validate_counts("apex_")
        assert all(
            all(q[k] == times[int(q["index"])][k] for k in ("group", "charge", "fraction", "ppm"))
            for q in apex
        )
        best = min(controls, key=lambda x: float(x["median_gap_min"]))
        assert float(best["median_gap_min"]) < 0.5 * float(controls[0]["median_gap_min"])
        assert int(best["same_estimated_scan"]) > int(controls[0]["same_estimated_scan"])
        for r in rows("apex_local"):
            selected = [q for q in apex if q["group"] == r["group"]]
            assert len(selected) == int(r["finite_offset"])
            assert sum(number(q, "local_same_z_min") <= 0.05 for q in selected) == int(
                r["same_z_local_gap_le_0_05_min"]
            )
    verify_phases(times)
    print("Verified E114 timing counts, E102 overlap, calibration and simulated repeats.")


if __name__ == "__main__":
    verify()
