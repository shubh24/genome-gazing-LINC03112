"""Offline consistency checks for the mammal comparison."""

import csv
import hashlib
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / (name + ".csv")).open() as source:
        return list(csv.DictReader(source))


def context(window, start):
    if start and start != "ATG":
        return "no_ATG"
    if not window:
        return "missing"
    assert len(window) == 17 and window[10:13] == "ATG"
    assert set(window) <= set("ACGT")
    return {
        (True, True): "both",
        (True, False): "minus3",
        (False, True): "plus4",
        (False, False): "neither",
    }[window[7] in "AG", window[13] == "G"]


def check():
    for record in read("sources"):
        if record["source"] == "repository":
            raw = (HERE.parents[1] / record["name"]).read_bytes()
            assert hashlib.sha256(raw).hexdigest() == record["sha256"]
    full = read("assemblies")
    by_id = {(r["panel"], r["assembly"]): r for r in full}
    assert len(full) == len(by_id) == 395
    assert Counter(r["panel"] for r in full) == {
        "cactus447": 177,
        "multiz470": 202,
        "multiz100": 9,
        "EPO": 7,
    }
    assert sum(r["reason"].startswith("usable_A") for r in read("coverage")) == len(
        full
    )
    interval = {r["assembly"]: r for r in read("intervals")}
    assert Counter(r["status"] for r in interval.values()) == {
        "verified": 117,
        "no_accession": 28,
        "unknown_bases_or_length": 7,
        "mismatch": 1,
    }
    rows = read("species")
    index = {r["species"]: r for r in rows}
    assert len(index) == len(rows) == 334
    assert set(index) == {r["species"] for r in full}
    h = index["Homo_sapiens"]
    assert h["A_site"] == "chrX:2584154" and h["A_strand"] == "-"
    assert h["A_context"] == "CGCTGGGGCCATGCAGT"
    assert h["B_context"] == "AGCATTGCGGATGCGGC"
    for r in rows:
        old = by_id[r["panel"], r["assembly"]]
        assert old["unknown_B_interval"] == r["original_unknown_B_interval"]
        if r["interval_verified"] == "1":
            assert interval[r["assembly"]]["status"] == "verified"
            assert old["A_sha256"] == r["A_sha256"]
        else:
            assert all(r[k] == v for k, v in old.items())
        for name, start in [
            ("A", "ATG"),
            ("B", r["B_aligned_triplet"]),
            ("fixed", r["B_fixed_triplet"]),
        ]:
            w = r[name + "_context"]
            assert context(w, start) == r[name + "_class"]
            if w:
                assert w[10:13] == start
                if name != "fixed":
                    assert (w[7], w[13]) == (r[name + "_minus3"], r[name + "_plus4"])
        if r["B_distance"] == "106":
            assert r["B_aligned_triplet"] == r["B_fixed_triplet"]
            assert r["B_context"] == r["fixed_context"]
        if r["B_stop"]:
            assert r["unknown_B_interval"] == "0" and r["B_aligned_triplet"] == "ATG"
            assert (int(r["B_distance"]) + int(r["B_stop"])) % 3 == 0
        assert r["A_codon38"][2] == r["overlap113"][0]
    for line in read("summary"):
        values = Counter(
            r[line["locus"] + "_class"] for r in rows if r["group"] == line["group"]
        )
        assert sum(values.values()) == int(line["total"])
        assert all(
            values[x] == int(line[x])
            for x in ["both", "minus3", "plus4", "neither", "no_ATG", "missing"]
        )
    strict = read("strict")
    assert strict == [
        r
        for r in rows
        if r["B_aligned_triplet"] == "ATG"
        and r["unknown_B_interval"] == "0"
        and r["B_context"]
    ]
    for group, n, exact, n106, tga in [
        ("ape", 20, 19, 17, 17),
        ("other_primate", 134, 100, 126, 1),
        ("other_mammal", 98, 0, 52, 4),
    ]:
        sub = [r for r in strict if r["group"] == group]
        assert len(sub) == n
        assert (
            sum(
                r["A_context"] == h["A_context"] and r["B_context"] == h["B_context"]
                for r in sub
            )
            == exact
        )
        match = [r for r in sub if r["B_distance"] == "106"]
        assert len(match) == n106
        assert Counter(r["B_stop"] for r in match) == Counter(
            {"113": tga, "": n106 - tga}
        )
        assert all((r["B_stop"] == "113") == (r["overlap113"] == "TGA") for r in match)
    assert {
        r["species"] for r in strict if r["group"] != "ape" and r["B_stop"] == "113"
    } == {
        "Nycticebus_coucang",
        "Sus_scrofa",
        "Catagonus_wagneri",
        "Pteropus_giganteus",
        "Pteropus_pselaphon",
    }
    assert index["Macaca_nemestrina"]["B_stop"] == "-59"
    assert index["Hoolock_leuconedys"]["B_distance"] == "107"
    assert index["Rousettus_madagascariensis"]["unknown_B_interval"] == "9"
    for species in ["Rousettus_aegyptiacus", "Rousettus_leschenaultii"]:
        assert index[species]["interval_verified"] == "1"
        assert index[species]["overlap113"] == "CGA"
    print(
        "Checked 334 species, 252 continuous paired start intervals, 195 with spacing 106."
    )


if __name__ == "__main__":
    check()
