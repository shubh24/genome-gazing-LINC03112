"""Check the saved comparison without a network connection. Run in this folder."""

from pathlib import Path

from birds_fish import evaluate
from diagram import chart
from integrate import (
    HEAD,
    HUMAN,
    clades,
    code,
    codons,
    examples,
    projected,
    read,
    short,
    site_groups,
    sites,
    summary,
)


def verify(name, rows):
    assert [list(r.values()) for r in read(name)] == [
        list(map(str, r)) for r in rows
    ], name


all_species = read("../kozak_mammals/species")
pairs = read("paired")
mapping = {x["species"]: x for x in pairs}
assert len(mapping) == len(pairs)
assert list(pairs[0]) == HEAD.split()
assert set(mapping) == {
    r["species"] for r in read("../kozak_mammals/strict") if r["B_distance"] == "106"
}
lookup = {r["window"]: r for r in read("lookup")}
model = {k: (int(v["index"]),) for k, v in lookup.items()}
assert all(
    int(r["lower"]) <= int(r["index"]) <= int(r["upper"])
    and r["in_figure4"] == "0"
    and 0 < float(r["percentile"]) < 100
    for r in lookup.values()
)
assert {w[4:15] for d in read("windows") for w in (d["A17"], d["B17"])} == set(model)
for r in read("../kozak_measure/contexts"):
    if r["context"] in model:
        assert r["model"] == lookup[r["context"]]["index"]
verify("paired", projected(all_species, model))
verify("windows", sites(all_species, model))
verify("groups", summary(pairs))
verify("site_groups", site_groups(read("windows")))
verify("second", codons(pairs))
verify("clades", [*clades(pairs, "all"), *clades(pairs, "cactus447")])
verify("example", examples())
assert HUMAN == ("CGCTGGGGCCATGCAGT", "AGCATTGCGGATGCGGC")
assert [model[k][0] for k in short(HUMAN)] == [92, 50]
h, g = (mapping[s] for s in ["Homo_sapiens", "Chlorocebus_sabaeus"])
assert h["matches_17"] == g["matches_17"] == "1"
assert (h["stop113"], g["stop113"]) == ("1", "0")
hum, green = read("example")
assert hum["predicted_A_with_stop"] == green["predicted_A_with_stop"]
assert [x["bases112to116"] for x in (hum, green)] == ["TGTGA", "TGCGA"]
assert code["TGT"] == code["TGC"] == "C" and code["TGA"] == "*" and code["CGA"] == "R"
assert len(code) == 64
assert all(x["permits_G_at_plus4"] == "0" for x in read("second"))
assert all(
    int(r["A_index"]) > int(r["B_index"])
    and r["A_features"] == "1"
    and r["B_features"] == "0"
    and r["earlier_stop"] == "0"
    for r in pairs
)
assert sum(int(r["extra_ATG"]) for r in pairs) == 1
assert "Hoolock_leuconedys" not in mapping
assert all(
    mapping[s]["stop113"] == "1"
    for s in ("Nycticebus_coucang", "Sus_scrofa", "Pteropus_pselaphon")
)
assert mapping["Rousettus_leschenaultii"]["matches_11"] == "1"
print(
    "Verified paired Kozak contexts in",
    len(pairs),
    "references and",
    len(read("windows")),
    "pairs of windows.",
)
assert Path("overlap.svg").read_text() == chart()
prior = {(r["assembly"], r["chr"]): r for r in read("../animalstarts/sequences")}
bf = read("birds_fish")
verify(
    "birds_fish",
    evaluate(
        [
            [
                r[k]
                for k in (
                    "assembly",
                    "chr",
                    "A17",
                    "triplet_minus106",
                    "A_DNA",
                    "url",
                    "context_sha256",
                )
            ]
            for r in bf
        ]
    ),
)
for r in bf:
    ref = prior[r["assembly"], r["chr"]]
    for k in ("triplet_minus106", "context_sha256"):
        assert r[k] == ref[k]
    assert ref["matching_residues"] == r["matching_amino_acids"]
    assert r["triplet_minus106"] != "ATG"
assert [(r["different_codons"], r["synonymous"]) for r in bf] == [
    ("29", "29"),
    ("19", "18"),
    ("10", "10"),
]
assert len(pairs) == 195 and len(read("windows")) == 211
