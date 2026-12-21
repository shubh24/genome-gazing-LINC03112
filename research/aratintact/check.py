"""Offline checks for E118. No access to the temporary data."""

import itertools

from assignments import (
    ACETYL,
    HERE,
    MASS,
    SHIFTS,
    A,
    H,
    human,
    neutral,
    read,
    score,
    targets,
)
from original import find, group_targets, quality


def records(n):
    return read(HERE / (n + ".csv"))


coding = dict(
    zip(
        map("".join, itertools.product("TCAG", repeat=3)),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
)
(ref,) = records("reference")
dna = ref["coding_plus_stop"]
assert (
    len(dna) == 129
    and "".join(coding[dna[i : i + 3]] for i in range(0, 129, 3)) == A + "*"
)
assert ref["context_sha256"] == next(
    r["context_sha256"]
    for r in read(HERE.parent / "animalstarts" / "sequences.csv")
    if r["assembly"] == "rn7"
)
assert ref["protein"] == A and round(neutral(A), 6) == 4744.596669 and len(A) == 42
assert [(i, h, r) for i, (h, r) in enumerate(zip(human, A), 1) if h != r] == [
    (3, "S", "P"),
    (5, "I", "V"),
    (12, "I", "L"),
    (18, "I", "V"),
    (36, "V", "A"),
    (42, "I", "L"),
]
assert [list(r.values()) for r in records("targets")] == [
    list(map(str, v)) for v in targets()
]
for _, z, m, x, y, q in targets():
    assert abs((x - H) * z - m) < 1e-5
    assert find([x, y, q], [1, 2, 3], [x, y, q])
    assert not find([x, y], [1, 2], [x, y, q])
assign = records("assignments")
assert len(assign) == 9 and sum(int(x["rows"]) for x in assign) == 4772
hipp = [x for x in assign if x["group"].startswith(("PH", "LHi"))]
assert sum(int(x["rows"]) for x in hipp) == 1487
assert not records("matches")
assert max(int(r["max_shared_IL"]) for r in assign) == 4
assert all(
    not any(
        int(r[k])
        for k in [
            "exact_A",
            "exact8_IL",
            "observed_mass_matches",
            "at_least_A_KD19_at35_49",
        ]
    )
    for r in assign
)
a = records("eligibility")
c = records("controls")
assert len(a) == 344 and len(c) == 72
assert {(r["group"], r["row"]) for r in a if r["control"] == "1"} == {
    (r["group"], r["row"]) for r in c
}
for r in c:
    seq = r["sequence"]
    assert (
        len(seq) == int(r["length"]) and 35 <= len(seq) <= 49 and score(seq) < score(A)
    )
    theory = neutral(seq) + int(r["acetyl"]) * ACETYL
    assert (
        abs(float(r["mass"]) - theory) < 1e-6
        and abs(float(r["reported_Da"]) / theory - 1) < 15e-6
    )
    assert int(r["scan_first"]) <= int(r["scan_last"])
for name, n in [("LHi", 7), ("PH", 24)]:
    t, r, g = group_targets(name)
    assert len(t) == len(r) + 4 == n + 6
    assert set(t) == {k[0] for k in g}
# Peaks generated from the known sequence must pass. Blank spectra must fail.
for shift in SHIFTS.values():
    masses = [MASS[c] for c in A]
    bb = [sum(masses[:i]) + H + shift for i in range(1, len(A))]
    yy = [sum(masses[i:]) + H + 18.010565 for i in range(1, len(A))]
    assert quality(A, shift, sorted(bb + yy), 4, 0.01)[:2] == (41, 1)
    assert quality(A, shift, [], 4, 0.05)[:2] == (0, 0)
print(
    "E118 verified the rat reference, four masses, 4,772 assignments and 72 control entries."
)
alt = records("alternative")
assert len(alt) == 4 and len({q["piece"] for q in alt}) == 2
for r in alt:
    assert r["tested_forms"] == "989"
    i, j = int(r["start"]) - 1, int(r["end"])
    assert r["whole_sequence"][i:j] == r["piece"]
    m = neutral(r["piece"]) + int(r["acetyl"]) * ACETYL
    assert abs(float(r["piece_Da"]) - m) < 1e-6
    assert abs(float(r["observed_Da"]) / m - 1) < 2.4e-6
    assert 38e-6 < abs(float(r["observed_Da"]) / neutral(A) - 1) < 42e-6
print("Two candidate 41-residue forms of thymosin have the same mass.")


def verify_original(group):
    survey = records(group + "_survey")
    fr = records(group + "_fragments")
    summary = records(group + "_summary")
    (raw,) = records(group + "_raw")
    assert int(raw["scans"]) == int(raw["MS1"]) + int(raw["MS2"])
    tests, ranges, tgts = group_targets(group)
    assert {r["form"] for r in summary} == set(tests)
    hits = {(r["form"], int(r["z"]), r["scan"]) for r in survey}
    assert len(hits) == len(survey)
    for r in survey:
        for j in range(3):
            assert (
                abs(float(r["ppm" + str(j)])) <= 15 and float(r["signal" + str(j)]) > 0
            )
    for r in fr:
        seq = tests[r["form"]][0]
        assert int(r["survey_match"]) == int(
            (r["form"], int(r["z"]), r["survey"]) in hits
        )
        assert int(r["scan"]) > int(r["survey"])
        assert int(r["nominal"]) or int(r["isolated"])
        for k in ("", "01"):
            positions = list(map(int, r["positions" + k].split()))
            assert len(positions) == len(set(positions)) == int(r["cuts" + k])
            passed = (
                len(positions) >= 6
                and min(positions) <= 10
                and max(positions) >= len(seq) - 10
                and int(r["b" + k]) >= 2
                and int(r["y" + k]) >= 2
            )
            assert int(r["pass" + k]) == int(passed)
    for row in summary:
        name = row["form"]
        f = [r for r in fr if r["form"] == name and int(r["isolated"])]
        s = [r for r in survey if r["form"] == name]
        ok = [r for r in f if int(r["survey_match"])]
        both = [r for r in ok if int(r["pass"])]
        assert len(s) == int(row["MS1_isotopes"])
        assert sum(int(r["previous"]) for r in s) == int(row["adjacent"])
        assert len(f) == int(row["MS2_isolated"])
        assert sum(int(r["pass"]) for r in f) == int(row["MS2_pass"])
        assert len(ok) == int(row["MS2_survey"])
        assert len(both) == int(row["MS2_survey_pass"])
        assert sum(int(r["reported_range"]) for r in both) == int(
            row["within_range_pass"]
        )
        assert sum(int(r["pass01"]) for r in ok) == int(row["MS2_survey_pass01"])
    print(
        "Verified",
        group,
        len(survey),
        "survey matches and",
        len(fr),
        "fragment comparisons",
    )


for group in ["LHi", "PH"]:
    if (HERE / (group + "_raw.csv")).exists():
        verify_original(group)


def parser_test():
    """Check both floating point formats, tags, and a compressed peak array."""
    import base64
    import io
    import struct
    import zlib

    from original import mzml

    def peak_array(key, values, compressed):
        fmt = "f" if compressed else "d"
        vals = struct.pack("<" + str(len(values)) + fmt, *values)
        if compressed:
            vals = zlib.compress(vals)
        values = base64.b64encode(vals).decode()
        tags = (
            key,
            "1000521" if compressed else "1000523",
            "1000574" if compressed else "1000576",
        )
        return (
            "<binaryDataArray>"
            + "".join('<cvParam accession="MS:' + k + '"/>' for k in tags)
            + "<binary>"
            + values
            + "</binary></binaryDataArray>"
        )

    p = [
        ("1000511", 2),
        ("1000016", 3.2),
        ("1000827", 950.29),
        ("1000828", 7.5),
        ("1000829", 7.5),
        ("1000744", 950.29),
        ("1000041", 5),
        ("1000127", ""),
    ]
    xml = '<mzML xmlns="http://psi.hupo.org/ms/mzml"><spectrum id="scan=11" defaultArrayLength="2">'
    xml += "".join(
        f'<cvParam accession="MS:{key}" value="{value}"/>' for key, value in p
    )
    xml += peak_array("1000514", [985.125, 990.0], False) + peak_array(
        "1000515", [100.0, 200.0], True
    )
    xml += "</spectrum></mzML>"
    (spec,) = mzml(io.BytesIO(xml.encode()))
    assert spec == (
        11,
        3.2,
        2,
        (950.29, 7.5, 7.5, 950.29, 5),
        [985.125, 990.0],
        [100.0, 200.0],
        (1, 1),
    )


parser_test()


def aggregate(group):
    out = records(group + "_counts")
    assert [r["group"] for r in out] == ["A", "known", "thymosin"]
    s = records(group + "_survey")
    fr = records(group + "_fragments")
    for row, prefix in zip(out, ["rat_", "control_", "thymosin_"]):
        sub = [r for r in s if r["form"].startswith(prefix)]
        frag = [r for r in fr if r["form"].startswith(prefix) and int(r["isolated"])]
        paired = [r for r in frag if int(r["survey_match"])]
        valid = [r for r in paired if int(r["pass"])]
        assert int(row["surveys"]) == len({r["scan"] for r in sub})
        assert int(row["repeated_surveys"]) == len(
            {r["scan"] for r in sub if r["previous"] == "1"}
        )
        assert int(row["MS2"]) == len({r["scan"] for r in frag})
        assert int(row["MS2_with_survey"]) == len({r["scan"] for r in paired})
        assert int(row["both"]) == len({r["scan"] for r in valid})
        assert int(row["both01"]) == len(
            {r["scan"] for r in paired if r["pass01"] == "1"}
        )
        assert int(row["with_both_in_range"]) == len(
            {r["form"] for r in valid if r["reported_range"] == "1"}
        )
    cmp = records(group + "_comparison")
    for r in cmp:
        peaks = [float(r[k]) for k in ["mono", "first", "second"]]
        assert sum(float(r["low"]) <= m <= float(r["high"]) for m in peaks) == int(
            r["predicted_inside"]
        )
    return out, cmp


def verify_lhi():
    (a, c, t), cmp = aggregate("LHi")
    assert [
        int(a[k])
        for k in "surveys repeated_surveys MS2 pass_fragment MS2_with_survey both both01".split()
    ] == [62, 0, 285, 61, 3, 1, 0]
    assert c["with_both_in_range"] == "7"
    (main,) = [
        r
        for r in cmp
        if r["form"].startswith("rat_") and int(r["pass"]) and int(r["survey_match"])
    ]
    assert [
        int(main[k])
        for k in "scan reported_z z cuts cuts01 predicted_inside shuffled_ge_of999".split()
    ] == [8931, 6, 5, 9, 1, 1, 289]
    for form, pair in [
        ("rat_base", [1, 0]),
        ("thymosin_1", [18, 33]),
        ("thymosin_2", [6, 9]),
    ]:
        assert [
            int(r["cuts01"])
            for r in cmp
            if r["form"] == form and r["scan"] in ("2498", "2520")
        ] == pair


verify_lhi()


def verify_neighbors(group):
    from neighbors import runs

    ts = [949.8 + j * 0.2 for j in range(6)]
    assert runs(ts[1:4], [100] * 3, ts)[0] == {1}
    assert not runs(ts[::2], [100] * 3, ts)[0]
    rows = records(group + "_neighbors")
    counts = records(group + "_counts")
    pairs = records(group + "_pairs")
    fr = records(group + "_paired_fragments")
    for r in rows:
        assert int(r["first"]) <= int(r["extended"])
        assert int(r["first_repeat"]) <= int(r["extended_repeat"]) <= int(r["extended"])
        if r["shift_Da"] != "0":
            assert not any(r[k] for k in ("fragment", "main", "tight"))
        else:
            assert max(int(r["main"]), int(r["tight"])) <= int(r["fragment"])
    for original in counts:
        (x,) = [
            r for r in rows if r["form"] == original["group"] and r["shift_Da"] == "0"
        ]
        assert (x["first"], x["first_repeat"]) == (
            original["surveys"],
            original["repeated_surveys"],
        )
    (x,) = [r for r in rows if r["form"] == "A" and r["shift_Da"] == "0"]
    assert int(x["extended_repeat"]) == len({r["survey"] for r in pairs})
    assert int(x["fragment"]) == len({r["scan"] for r in fr})
    for row in pairs:
        assert int(row["previous"]) < int(row["survey"])
        for field in ["previous_index_ppm_intensity", "current_index_ppm_intensity"]:
            keys = set()
            for token in row[field].split():
                idx, values = token.split("=")
                ppm, intensity = map(float, values.split("/"))
                assert 0 <= int(idx) <= 5 and abs(ppm) <= 15 and intensity > 0
                keys.add(int(idx))
            assert any({i, i + 1, i + 2}.issubset(keys) for i in range(4))
    for key in ("main", "tight"):
        assert int(x[key]) == len({r["scan"] for r in fr if r[key] == "1"})
    for r in fr:
        assert any(all(p[k] == r[k] for k in ("survey", "form", "z")) for p in pairs)
    print(
        "Verified",
        group,
        "and",
        x["extended_repeat"],
        "survey repeats with the extended rule.",
    )


verify_neighbors("LHi")


def verify_membrane(group):
    from membrane import tests

    panel = records("membrane")
    assert len(panel) == 9
    assert {r["gene"] for r in panel if float(r["KD19"]) >= 2} == {
        "Ost4",
        "Pln",
        "Smim3",
        "Sln",
    }
    assert {r["gene"] for r in panel if score(r["sequence"]) >= score(A)} == {"Pln"}
    for r in panel:
        assert len(r["sequence"]) == int(r["length"]) and 30 <= len(r["sequence"]) <= 60
        assert round(score(r["sequence"]) / 190, 6) == float(r["KD19"])
    assigned = records("membrane_assignments")
    assert len(assigned) == 27 and not any(
        int(r[k]) for r in assigned for k in ["piece8", "full", "no_initial_M"]
    )
    expected = tests()
    frag = records(group + "_membrane_fragments")
    tab = records(group + "_membrane")
    assert {r["gene"] for r in tab} == {r["gene"] for r in panel}
    for r in frag:
        assert (r["gene"], r["form"], int(r["z"])) in expected
        assert int(r["survey"]) < int(r["scan"])
        if int(r["main"]):
            assert int(r["cuts"]) >= 6 and 0 <= int(r["shuffled_ge_of999"]) <= 999
        else:
            assert r["shuffled_ge_of999"] == ""
    for r in tab:
        sub = [f for f in frag if f["gene"] == r["gene"]]
        assert int(r["fragment"]) == len({f["scan"] for f in sub})
        for field in ("main", "tight", "selected"):
            assert int(r[field]) == len({f["scan"] for f in sub if int(f[field])})
        assert int(r["repeated_main"]) == len(
            {f["scan"] for f in sub if int(f["main"]) and int(f["previous"])}
        )
    print("Verified nine separate membrane comparisons in", group)


verify_membrane("LHi")


def verify_ph():
    (a, c, t), cmp = aggregate("PH")
    assert [
        int(a[k])
        for k in "surveys repeated_surveys MS2 pass_fragment MS2_with_survey both both01 selected_charge_mass".split()
    ] == [174, 7, 845, 771, 20, 20, 17, 0]
    assert c["with_both_in_range"] == "23"
    matches = [
        r for r in cmp if r["form"].startswith("rat_") and int(r["survey_match"])
    ]
    assert len(matches) == 21 and len({r["scan"] for r in matches}) == 20
    assert min(int(r["shuffled_ge_of999"]) for r in matches) == 36
    for label, pair in [
        ("rat_base", [4, 4]),
        ("thymosin_1", [32, 34]),
        ("thymosin_2", [19, 17]),
    ]:
        assert [
            int(r["cuts01"])
            for r in cmp
            if r["form"] == label and r["scan"] in ("2419", "2443")
        ] == pair
    cs = [r for r in records("PH_summary") if r["form"].startswith("control_")]
    assert [r["form"] for r in cs if not int(r["within_range_pass"])] == ["control_229"]
    assert {r["form"] for r in cs if r["length"] == "42"} == {
        "control_229",
        "control_215",
    }
    assert next(r["KD19"] for r in cs if r["form"] == "control_171") == "1.784211"


def verify_extra(group):
    from specificity import jobs, strongest

    assert strongest(list(range(25)) + [100], list(range(25)) + [1]) == list(
        range(15, 25)
    ) + [100]
    actual = records(group + "_specificity")
    selection, ts = jobs(group)
    assert {(int(r["scan"]), r["form"], int(r["z"]), r["kind"]) for r in actual} == {
        (i, f, z, v)
        for i, entries in selection.items()
        for (f, z), v in entries.items()
    }
    for r in actual:
        assert int(r["kept"]) <= int(r["peaks"])
        assert (
            0 <= int(r["kept_shuffled_ge_of999"]) <= 999
            and 0 <= int(r["shuffled_ge_of999"]) <= 999
        )
        for tag in ("", "kept_"):
            if int(r[tag + "pass01"]):
                assert int(r[tag + "cuts01"]) >= 6
    rat = [r for r in actual if r["kind"] in ("A", "extended", "mass")]
    assert max(int(r["kept_cuts01"]) for r in rat) <= 2
    assert not any(int(r["kept_pass01"]) for r in rat)
    matching = [r for r in rat if abs(float(r["closest_ppm"])) <= 15]
    assert len(matching) == (14 if group == "PH" else 0)
    assert not any(r["z"] == r["charge"] for r in matching)
    controls = [r for r in actual if r["kind"] == "known"]
    assert len({r["form"] for r in controls}) == (21 if group == "PH" else 7)
    assert len({r["form"] for r in controls if int(r["kept_pass01"])}) == (
        10 if group == "PH" else 4
    )
    near = [r for r in actual if r["kind"] == "near"]
    assert len(near) == 6 and not any(
        int(r["kept_cuts01"]) for r in near if r["form"] == "rat_base"
    )
    assert [int(r["kept_cuts01"]) for r in near if r["form"] == "thymosin_1"] == (
        [12, 13] if group == "PH" else [10, 15]
    )
    if group == "PH":
        assert sum(int(r["charge"]) == 0 for r in matching) == 12
        (close,) = [r for r in matching if r["kind"] == "A"]
        assert [
            int(close[k]) for k in ("scan", "peaks", "kept", "cuts01", "kept_cuts01")
        ] == [3734, 4966, 156, 9, 0]
        for scan, n in [("6278", 13), ("8910", 9)]:
            (x,) = [r for r in actual if r["scan"] == scan]
            assert (
                int(x["kept_cuts01"]) == n
                and x["kept_pass01"] == "1"
                and x["kept_shuffled_ge_of999"] == "0"
            )
        spacing = records("PH_spacing")
        assert len({r["scan"] for r in spacing}) == 9
        assert {
            i
            for i in {r["scan"] for r in spacing}
            if all(
                any(r["scan"] == i and r["matches"] == k for r in spacing)
                for k in ("0", "1", "2")
            )
        } == {"3734"}
        assert len([r for r in actual if r["kind"] == "other"]) == 5
    print("Verified", group, "specificity checks in", len(actual), "comparisons.")


verify_ph()
verify_neighbors("PH")
verify_membrane("PH")
for name in ("LHi", "PH"):
    verify_extra(name)
for key, n in [("MS1", 10970), ("MS2", 11051)]:
    assert sum(int(records(g + "_raw")[0][key]) for g in ("LHi", "PH")) == n
