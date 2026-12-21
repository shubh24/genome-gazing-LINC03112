"""Compare matched A and B starts with their downstream stop in each species."""

import csv
import itertools
import sys
from collections import Counter

sys.path.insert(0, "../../rna-pairs")
sys.path.insert(0, "../kozak_measure")
from fields import rc, sub
from scores import features, figure4, table, write

code = dict(
    zip(
        map("".join, itertools.product("TCAG", repeat=3)),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
)


def read(name):
    with open(name + ".csv") as f:
        return list(csv.DictReader(f))


def window(start):
    return rc(sub(start - 6, start + 10))


HUMAN = (window(2584154), window(2584260))
assert all(len(s) == 17 and s[10:13] == "ATG" for s in HUMAN)


def keys(pair):
    return "".join(s[7] + s[13] for s in pair)


def short(pair):
    return tuple(s[4:15] for s in pair)


def canonical(w):
    return len(w) == 17 and w[10:13] == "ATG" and set(w) <= set("ACGT")


def entry(r, require_complete=True):
    a, b = r["A_context"], r["B_context"]
    if require_complete and r["unknown_B_interval"] != "0":
        return
    if r["B_distance"] != "106" or not canonical(b) or not canonical(a):
        return
    assert r["B_aligned_triplet"] == r["B_fixed_triplet"] == "ATG"
    assert a[7] == r["A_minus3"] and a[13] == r["A_plus4"]
    assert b[7] == r["B_minus3"] and b[13] == r["B_plus4"]
    assert r["A_codon38"][2] == r["overlap113"][0]
    return a, b


def projected(rows, scores):
    out = []
    for r in rows:
        pair = entry(r)
        if not pair:
            continue
        a, b = pair
        u, v = short(pair)
        score_a, score_b = scores[u][0], scores[v][0]
        skip = int(any("ATG" in x[:6] for x in (u, v)))
        early = r["B_stop"] != "" and int(r["B_stop"]) < 113
        c, d = r["A_codon38"], r["overlap113"]
        if not early:
            assert (r["B_stop"] == "113") == (code[d] == "*")
        out.append(
            [
                r["species"],
                r["group"],
                r["panel"],
                r["assembly"],
                a,
                b,
                int(keys(pair) == keys(HUMAN)),
                int(short(pair) == short(HUMAN)),
                int(pair == HUMAN),
                features(u),
                features(v),
                score_a,
                score_b,
                skip,
                c,
                code[c],
                d,
                code[d],
                int(early),
                int(r["B_stop"] == "113"),
            ]
        )
    return out


HEAD = "species group panel assembly A17 B17 matches_key matches_11 matches_17 A_features B_features A_index B_index extra_ATG A38 amino38 triplet113 B_at113 earlier_stop stop113"


def summary(data):
    rows = []
    for group in ("ape", "other_primate", "other_mammal"):
        subset = [r for r in data if r["group"] == group]
        for rule in [
            "paired",
            "no_extra_ATG",
            "matches_key",
            "matches_11",
            "matches_17",
        ]:

            def use(r, rule=rule):
                if rule == "paired":
                    return True
                if rule == "no_extra_ATG":
                    return r["extra_ATG"] == "0"
                return r[rule] == "1"

            subrows = [r for r in subset if use(r)]

            def n(pred, subrows=subrows):
                return sum(pred(r) for r in subrows)

            rows.append(
                [
                    group,
                    rule,
                    len(subrows),
                    n(lambda r: int(r["A_index"]) > int(r["B_index"])),
                    n(lambda r: int(r["A_features"]) > int(r["B_features"])),
                    n(lambda r: r["amino38"] == "C"),
                    n(lambda r: r["triplet113"] == "TGA"),
                    n(lambda r: r["triplet113"] == "CGA"),
                    n(lambda r: r["stop113"] == "1"),
                    n(lambda r: r["earlier_stop"] == "1"),
                ]
            )
    return rows


def codons(rows):
    result = []
    for key in ["A17", "B17"]:
        for group in ["ape", "other_primate", "other_mammal"]:
            freq = Counter(r[key][13:16] for r in rows if r["group"] == group)
            for codon, n in sorted(freq.items()):
                aa = code[codon]
                same = sorted(k for k, v in code.items() if v == aa)
                result.append(
                    [
                        key[0],
                        group,
                        codon,
                        aa,
                        n,
                        " ".join(same),
                        int(any(k[0] == "G" for k in same)),
                    ]
                )
    return result


def site_groups(rows):
    for group in ("ape", "other_primate", "other_mammal"):
        for method in ("complete", "windows_only", "cactus_complete"):
            candidates = [
                r
                for r in rows
                if r["group"] == group
                and (method == "windows_only" or r["unknown_B_interval"] == "0")
                and (method != "cactus_complete" or r["panel"] == "cactus447")
            ]

            def count(test, candidates=candidates):
                return sum(test(r) for r in candidates)

            yield [
                group,
                method,
                len(candidates),
                count(lambda r: r["unknown_B_interval"] != "0"),
                count(lambda r: int(r["A_index"]) > int(r["B_index"])),
                count(lambda r: r["matches_key"] == "1"),
                count(lambda r: r["matches_11"] == "1"),
                count(lambda r: r["matches_17"] == "1"),
                count(lambda r: r["A17"] == HUMAN[0]),
                count(lambda r: r["B17"] == HUMAN[1]),
                count(lambda r: r["extra_ATG"] == "1"),
            ]


def sites(rows, scores):
    for r in rows:
        pair = entry(r, require_complete=False)
        if not pair:
            continue
        u, v = short(pair)
        assert r["unknown_B_interval"].isdigit()
        yield [
            r["species"],
            r["group"],
            r["panel"],
            r["assembly"],
            r["unknown_B_interval"],
            *pair,
            int(keys(pair) == keys(HUMAN)),
            int(short(pair) == short(HUMAN)),
            int(pair == HUMAN),
            scores[u][0],
            scores[v][0],
            int(any("ATG" in x[:6] for x in (u, v))),
        ]


def examples():
    frame = {r["assembly"]: r["A_DNA"] for r in read("../evolution/frames")}
    for name, tag in [("Human", "hg38"), ("Green monkey", "chlSab2")]:
        dna = frame[tag]
        assert len(dna) == 129
        protein = "".join(code[dna[i : i + 3]] for i in range(0, 129, 3))
        a, b = dna[111:114], dna[113:116]
        yield [name, tag, dna[111:116], a, code[a], b, code[b], protein]


# Extra check after examining the pooled results. Check one alignment separately.
# The genus sets refer only to callable records in this file.
GENERA = {
    "apes": "Gorilla Homo Hylobates Nomascus Pan Pongo Hoolock Symphalangus",
    "Old World monkeys": (
        "Allenopithecus Allochrocebus Cercocebus Cercopithecus Chlorocebus "
        "Colobus Lophocebus Macaca Mandrillus Miopithecus Nasalis Papio "
        "Piliocolobus Presbytis Pygathrix Rhinopithecus Semnopithecus "
        "Theropithecus Trachypithecus"
    ),
    "New World monkeys": (
        "Alouatta Aotus Ateles Callimico Callithrix Cebuella Cebus Lagothrix "
        "Leontocebus Leontopithecus Mico Pithecia Plecturocebus Saguinus Saimiri Sapajus"
    ),
    "other primates": "Daubentonia Eulemur Indri Lemur Microcebus Mirza Nycticebus",
}


def clades(rows, panel_id):
    panel = [
        r
        for r in rows
        if r["group"] != "other_mammal"
        and (r["panel"] == panel_id or panel_id == "all")
    ]
    assignments = Counter(g for group in GENERA.values() for g in group.split())
    assert all(assignments[r["species"].split("_")[0]] == 1 for r in panel)
    for label, names in GENERA.items():
        subrows = [r for r in panel if r["species"].split("_")[0] in names.split()]
        assert all((r["group"] == "ape") == (label == "apes") for r in subrows)
        if not subrows:
            continue
        yield [
            panel_id,
            label,
            len(subrows),
            *(
                sum(int(r[k]) for r in subrows)
                for k in (
                    "matches_key",
                    "matches_11",
                    "matches_17",
                    "stop113",
                    "earlier_stop",
                )
            ),
            sum(r["triplet113"] == "CGA" for r in subrows),
        ]


def write_all(records, scores, direct):
    rows = projected(records, scores)
    assert len({r[0] for r in rows}) == len(rows)
    write("paired", HEAD, rows)
    write(
        "windows",
        "species group panel assembly unknown_B_interval A17 B17 matches_key matches_11 matches_17 A_index B_index extra_ATG",
        sites(records, scores),
    )
    write(
        "example",
        "species assembly bases112to116 A38 A_translation B_triplet B_translation predicted_A_with_stop",
        examples(),
    )
    records = read("paired")
    write(
        "clades",
        "panel group n matches_key matches_11 matches_17 B_stop113 earlier_B_stop B_CGA",
        itertools.chain(clades(records, "all"), clades(records, "cactus447")),
    )
    write(
        "groups",
        "group filter n model_A_higher features_A_higher A38_cysteine triplet_TGA triplet_CGA B_stop113 B_earlier_stop",
        summary(records),
    )
    write(
        "second",
        "start group codon amino_acid n synonymous_codons permits_G_at_plus4",
        codons(records),
    )
    allsites = read("windows")
    write(
        "site_groups",
        "group filter n incomplete model_A_higher matches_key matches_11 matches_17 A17_human B17_human extra_ATG",
        site_groups(allsites),
    )
    keep = sorted({x[4:15] for v in allsites for x in [v["A17"], v["B17"]]})
    write(
        "lookup",
        "window index lower upper percentile in_figure4",
        [[k, *scores[k], int(k in direct)] for k in keep],
    )


if __name__ == "__main__":
    write_all(
        read("../kozak_mammals/species"), table(sys.argv[1]), figure4(sys.argv[1])
    )
