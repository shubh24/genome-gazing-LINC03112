"""Compare transcript-oriented sequence around candidate start codons."""

import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

from fetch import paths
from windows import remote

root = Path(__file__).resolve().parents[2]
work = Path(sys.argv[1])
sys.path.append(str(root / "rna-pairs"))
from fields import rc, sub

human = rc(sub(2584026, 2584154))
assert len(human) == 129


def write(name, fields, rows):
    with Path(name + ".csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields.split(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def digest(s):
    return hashlib.sha256(s.encode()).hexdigest()


def clean(s, n):
    return len(s) == n and set(s) <= set("ACGT")


def stop(s, p, a):
    if p is None or s[p : p + 3] != "ATG":
        return ""
    for i in range(p, a + 127, 3):
        if not clean(s[i : i + 3], 3):
            return ""
        if s[i : i + 3] in ("TAA", "TAG", "TGA"):
            return i - a
    return ""


def context(s, j):
    if j is None or j < 10 or not clean(s[j - 10 : j + 7], 17):
        return ("", "", "", "missing")
    w = s[j - 10 : j + 7]
    m, f = w[7], w[13]
    return (
        w,
        m,
        f,
        ("both" if f == "G" else "minus3")
        if m in "AG"
        else ("plus4" if f == "G" else "neither"),
    )


def label(s):
    if s.split("_")[0] in (
        "Homo",
        "Pan",
        "Gorilla",
        "Pongo",
        "Hylobates",
        "Hoolock",
        "Nomascus",
        "Symphalangus",
    ):
        return "ape"
    if s in primates or s in (
        "Nomascus_leucogenys",
        "Chlorocebus_sabaeus",
        "Macaca_fascicularis",
        "Otolemur_garnettii",
        "Cebus_imitator",
        "Mandrillus_leucophaeus",
        "Cercocebus_atys",
        "Propithecus_coquereli",
    ):
        return "other_primate"
    return "other_mammal"


def species(s):
    return "_".join(s.split("_")[:2])


def tree(n):
    return re.findall("([a-zA-Z0-9_]+):", (work / n).read_text())


names, sci = tree("tree"), tree("stree")
assert (
    len(set(names)) == len(names) == 447
    and names[1:] == sci[1:]
    and sci[0] == "Homo_sapiens"
)
primates = {species(x) for x in sci[: sci.index("Galeopterus_variegatus")]}
orig = dict(zip(names, sci))
assemblies = {
    "hg38": "Homo_sapiens",
    "cerSim1": "Ceratotherium_simum",
    "tupChi1": "Tupaia_chinensis",
    "rheMac3": "Macaca_mulatta",
    "panTro4": "Pan_troglodytes",
    "ponAbe2": "Pongo_abelii",
    "nomLeu3": "Nomascus_leucogenys",
    "macFas5": "Macaca_fascicularis",
    "chlSab2": "Chlorocebus_sabaeus",
    "otoGar3": "Otolemur_garnettii",
    "hetGla2": "Heterocephalus_glaber",
    "orcOrc1": "Orcinus_orca",
    "canFam3": "Canis_lupus",
    "odoRosDiv1": "Odobenus_rosmarus",
    "loxAfr3": "Loxodonta_africana",
    "chrAsi1": "Chrysochloris_asiatica",
    "dasNov3": "Dasypus_novemcinctus",
    "monDom5": "Monodelphis_domestica",
    "sarHar1": "Sarcophilus_harrisii",
    "macEug2": "Macropus_eugenii",
    "ornAna1": "Ornithorhynchus_anatinus",
}
fields = "species group panel assembly A_site A_strand A_context A_minus3 A_plus4 A_class B_aligned_triplet B_distance B_fixed_triplet B_context B_minus3 B_plus4 B_class B_stop A_codon38 overlap113 nearby_ATGs fixed_context fixed_class upstream_bases unknown_upstream unknown_B_interval A_sha256"
results = []
notes = []
sequences = {}


def record(panel, tag, sp, reason):
    notes.append({"panel": panel, "assembly": tag, "species": sp, "reason": reason})


def check(panel, tag, sp, ctg, first, direction, h, r):
    def fail(reason):
        record(panel, tag, sp, reason)

    bases = [i for i, x in enumerate(h) if x != "-"]
    assert h.replace("-", "")[-129:] == human
    al = bases[-129]
    seq = r.replace("-", "")
    a = len(r[:al].replace("-", ""))
    if r[al] == "-":
        return fail("A_start_gap")
    if len(seq) - a != 129:
        return fail("A_length_change")
    if not clean(seq[a:], 129):
        return fail("A_unknown_bases")
    if stop(seq, a, a) != 126:
        return fail("A_not_intact")
    start, minus, plus, cls = context(seq, a)
    if not start:
        return fail("A_context_incomplete")
    b = None
    trip = ""
    dist = ""
    if len(bases) >= 235:
        cols = bases[-235:-232]
        trip = "".join(r[i] for i in cols)
        group = r[cols[0] : cols[-1] + 1].replace("-", "")
        if clean(trip, 3) and trip == group:
            b = len(r[: cols[0]].replace("-", ""))
            dist = a - b
        else:
            trip = ""
    lead, m, f, bc = context(seq, b)
    if b is not None and trip != "ATG":
        bc = "no_ATG"
    fixed = a - 106
    candidate = (
        seq[fixed : fixed + 3]
        if fixed >= 0 and clean(seq[fixed : fixed + 3], 3)
        else ""
    )
    fc, _, _, fclass = context(seq, fixed)
    if candidate and candidate != "ATG":
        fclass = "no_ATG"
    nearby = " ".join(
        str(i - a) for i in range(max(a - 129, 0), a) if seq[i : i + 3] == "ATG"
    )
    site = ctg + ":" + str(first + direction * a)
    sequences[panel, tag] = seq
    results.append(
        dict(
            zip(
                fields.split(),
                [
                    sp,
                    label(sp),
                    panel,
                    tag,
                    site,
                    "+" if direction == 1 else "-",
                    start,
                    minus,
                    plus,
                    cls,
                    trip,
                    dist,
                    candidate,
                    lead,
                    m,
                    f,
                    bc,
                    stop(seq, b, a),
                    seq[a + 111 : a + 114],
                    seq[a + 113 : a + 116],
                    nearby,
                    fc,
                    fclass,
                    a,
                    sum(nt not in "ACGT" for nt in seq[max(0, a - 129) : a]),
                    sum(nt not in "ACGT" for nt in seq[b:a]) if b is not None else "",
                    digest(seq[a:]),
                ],
                strict=True,
            )
        )
    )
    record(panel, tag, sp, "usable_A" if trip else "usable_A_uncalled_aligned_B")


def maf(panel, blocks, tags):
    selected = []
    end = 2584025
    for lines in blocks:
        rows = [s.split() for s in lines if s.startswith("s ")]
        if not rows:
            continue
        assert rows[0][1] == "hg38.chrX" and rows[0][4] == "+"
        start, n = map(int, rows[0][2:4])
        if start + n <= 2584025:
            continue
        if start >= 2584283:
            break
        assert max(start, 2584025) == end
        end = start + n
        lo = max(2584025 - start, 0)
        left = [i for i, q in enumerate(rows[0][-1]) if q != "-"][lo]
        d = {r[1].split(".")[0]: r for r in rows}
        assert len(d) == len(rows)
        selected.append((d, left))
    assert end >= 2584283
    for tag, name in tags.items():
        sp = species(name)
        if tag not in selected[0][0]:
            record(panel, tag, sp, "no_A_anchor_block")
            continue
        h, s = [], []
        previous = None
        for d, left in selected:
            row = d.get(tag)
            if row is None:
                h.append(d["hg38"][-1][left:])
                s.append("-" * (len(d["hg38"][-1]) - left))
                continue
            if previous is not None:
                if row[1] != previous[1] or row[4] != previous[4]:
                    break
                span = int(row[2]) - int(previous[2]) - int(previous[3])
                if span:
                    if panel != "multiz470" or not 0 < span <= 1000:
                        break
                    h.append("-" * span)
                    s.append("N" * span)
            assert len(row[-1]) == len(d["hg38"][-1]) and len(
                row[-1].replace("-", "")
            ) == int(row[3])
            h.append(d["hg38"][-1][left:])
            s.append(row[-1][left:])
            previous = row
        if len("".join(h).replace("-", "")) < 129:
            record(panel, tag, sp, "A_discontinuous")
            continue
        r = previous
        top = int(r[2]) + int(r[3])
        first = top if r[4] == "+" else int(r[5]) - top + 1
        check(
            panel,
            tag,
            sp,
            r[1].split(".", 1)[1],
            first,
            -1 if r[4] == "+" else 1,
            rc("".join(h).upper()),
            rc("".join(s).upper()),
        )


js = json.loads((work / "main.json").read_text())
assert js["genome"] == "hg38"
maf("cactus447", [r["mafBlock"].split(";") for r in js["cactus447way"]], orig)
maf(
    "multiz100",
    [
        q.splitlines()
        for q in (root / "research/evolution/region.maf")
        .read_text()
        .split("a score=")[1:]
    ],
    assemblies,
)
ext = json.loads((root / "extended.json").read_text())[0]["alignments"]
H = ext[0]["seq"].upper()
assert ext[0]["strand"] == -1
end = [i for i, b in enumerate(H) if b != "-"][257] + 1
for d in ext:
    if d["seq_region"] == "Y":
        continue
    tag = d["species"]
    sp = species(tag.capitalize())
    s = d["seq"].upper()
    if (
        d["seq_region"] == "Composite"
        or len(s.replace("-", "")) != d["end"] - d["start"] + 1
    ):
        record("EPO", tag, sp, "uncertain_coordinates")
        continue
    check(
        "EPO",
        tag,
        sp,
        d["seq_region"],
        d["start"] if d["strand"] == 1 else d["end"],
        d["strand"],
        H[:end],
        s[:end],
    )
# The UCSC description lists DNA Zoo assemblies by name only.
dna_zoo = {
    "Macaca_fuscata": "HLmacFus1",
    "Allenopithecus_nigroviridis": "HLallNig1",
    "Saimiri_boliviensis": "HLsaiBol1",
    "Callithrix_pygmaea": "HLcalPym1",
    "Eulemur_mongoz": "HLeulMon1",
    "Eulemur_flavifrons": "HLeulFla1",
    "Neofelis_nebulosa": "HLneoNeb1",
    "Erignathus_barbatus": "HLeriBar1",
    "Panthera_onca": "HLpanOnc2",
    "Mirounga_angustirostris": "HLmirAng2",
    "Odobenus_rosmarus": "HLodoRos1",
    "Ursus_americanus": "HLursAme2",
    "Cryptoprocta_ferox": "HLcryFer2",
    "Lycaon_pictus": "HLlycPic3",
    "Potos_flavus": "HLpotFla1",
    "Ailurus_fulgens": "HLailFul2",
    "Nasua_narica": "HLnasNar1",
    "Procyon_lotor": "HLproLot1",
    "Bassariscus_sumichrasti": "HLbasSum1",
    "Pteronura_brasiliensis": "HLpteBra2",
    "Rhinoceros_unicornis": "HLrhiUni1",
    "Tapirus_indicus": "HLtapInd2",
    "Equus_burchellii_boehmi": "HLequQuaBoe1",
    "Manis_tricuspis": "HLphaTri2",
    "Phocoena_phocoena": "HLphoPho2",
    "Tursiops_aduncus": "HLturAdu2",
    "Okapia_johnstoni": "HLokaJoh2",
    "Odocoileus_virginianus": "HLodoVir2",
    "Eubalaena_glacialis": "HLeubGla1",
    "Balaenoptera_edeni": "HLbalEde1",
    "Lama_glama": "HLlamGla1",
    "Peponocephala_electra": "HLpepEle1",
    "Giraffa_camelopardalis": "HLgirCam2",
    "Oryx_dammah": "HLoryDam1",
    "Connochaetes_taurinus": "HLconTau2",
    "Choloepus_hoffmanni": "HLchoHof3",
    "Pteropus_rufus": "HLpteRuf1",
    "Eidolon_dupreanum": "HLeidDup1",
    "Rousettus_madagascariensis": "HLrouMad1",
    "Myotis_septentrionalis": "HLmyoSep1",
    "Myotis_lucifugus": "HLmyoLuc1",
    "Castor_canadensis": "HLcasCan3",
    "Sylvilagus_bachmani": "HLsylBac1",
    "Coendou_prehensilis": "HLcoePre1",
    "Peromyscus_nasutus": "HLperNas1",
    "Peromyscus_crinitus": "HLperCri1",
    "Elephas_maximus": "HLeleMax1",
    "Didelphis_virginiana": "HLdidVir1",
    "Phalanger_gymnotis": "HLphaGym1",
    "Pseudochirops_cupreus": "HLpseCup1",
    "Macropus_giganteus": "HLmacGig1",
    "Pseudochirops_corinnae": "HLpseCor1",
    "Macropus_fuliginosus": "HLmacFul1",
    "Macropus_eugenii": "HLnotEug3",
    "Osphranter_rufus": "HLospRuf1",
    "Pseudocheirus_occidentalis": "HLpseOcc1",
}
db = {}
for m in re.findall(
    r"<tr><th>\d+</th>(.*?)</tr>", (work / "cons470").read_text(), re.DOTALL
):
    data = re.findall(r"<th[^>]*>(.*?)</th>", m)
    sp = data[2].strip().replace(" ", "_")
    v = re.sub("<[^>]*>", "", data[3])
    hit = re.search("HL[a-zA-Z]+[0-9]+", data[3])
    tag = hit.group() if hit else v.split("/")[-1].strip(") ")
    if tag.startswith("DNA zoo"):
        tag = dna_zoo[sp]
    if data[1].lower() == "primates":
        primates.add(species(sp))
    db[tag] = sp
assert len(db) == 470
m470 = json.loads((work / "multiz470way.json").read_text())["multiz470way"]
alist = {
    s.split()[1].split(".")[0]
    for row in m470
    for s in row["mafBlock"].split(";")
    if s.startswith("s ")
}
assert alist <= db.keys(), alist - db.keys()
maf("multiz470", [r["mafBlock"].split(";") for r in m470], db)
# Resolve two historical synonyms. NCBI identifies scaffold VSMF01126507.1
# as Microcebus jonahi. UCSC used a provisional species description.
aliases = {
    "Callithrix_pygmaea": "Cebuella_pygmaea",
    "Cebus_capucinus": "Cebus_imitator",
    "Microcebus_sp.": "Microcebus_jonahi",
}
for row in notes + results:
    row["species"] = aliases.get(row["species"], row["species"])
write("assemblies", fields, results)
write("coverage", "panel assembly species reason", notes)
chosen = {}
order = ["cactus447", "multiz100", "EPO", "multiz470"]
for row in sorted(results, key=lambda r: (order.index(r["panel"]), r["assembly"])):
    chosen.setdefault(row["species"], row.copy())
rows = sorted(
    chosen.values(),
    key=lambda r: (r["group"] != "ape", r["group"] != "other_primate", r["species"]),
)


def payload(name):
    if name.endswith(".json"):
        track = {"main.json": "cactus447way", "multiz470way.json": "multiz470way"}[name]
        data = json.loads((work / name).read_text())[track]
        return digest(json.dumps(data, sort_keys=True, separators=(",", ":")))
    return hashlib.sha256((work / name).read_bytes()).hexdigest()


inputs = [{"name": n, "sha256": payload(n), "source": url} for n, url in paths.items()]
for n in [
    "research/evolution/region.maf",
    "extended.json",
    "rna-pairs/locus.json",
    "human.json",
]:
    inputs.append(
        {
            "name": n,
            "sha256": hashlib.sha256((root / n).read_bytes()).hexdigest(),
            "source": "repository",
        }
    )
write("sources", "name sha256 source", inputs)
intervals = []
species_fields = fields + " original_unknown_B_interval interval_verified"
for row in rows:
    row["original_unknown_B_interval"] = row["unknown_B_interval"]
    row["interval_verified"] = 0
    if row["panel"] != "multiz470":
        continue
    tag = row["assembly"]
    dest = work / (tag + ".seq")
    url = remote(row)
    obs = {
        "assembly": tag,
        "source": url,
        "version": "",
        "status": "no_accession" if not url else "unavailable",
        "sha256": "",
    }
    intervals.append(obs)
    if not url or not dest.is_file():
        continue
    raw = dest.read_text().strip()
    if raw.startswith("{"):
        data = json.loads(raw)
        obs["version"] = data["genome"] + "." + data["chrom"]
        seq = data["dna"].upper()
    elif raw.startswith(">"):
        obs["version"] = raw.split()[0][1:].split(":")[0]
        seq = "".join(raw.splitlines()[1:]).upper()
    else:
        continue
    if row["A_strand"] == "-":
        seq = rc(seq)
    obs["sha256"] = digest(seq)
    # Compare all known bases, including both starts where observed.
    old = sequences["multiz470", tag]
    old = old[-258:]
    if not clean(seq, 258):
        obs["status"] = "unknown_bases_or_length"
        continue
    if any(x in "ACGT" and x != y for x, y in zip(old, seq[-len(old) :], strict=True)):
        obs["status"] = "mismatch"
        continue
    obs["status"] = "verified"
    row["interval_verified"] = 1
    assert digest(seq[-129:]) == row["A_sha256"]
    assert context(seq, 129)[0] == row["A_context"]
    if row["B_distance"] != "":
        b = 129 - row["B_distance"]
        if b >= 0:
            assert seq[b : b + 3] == row["B_aligned_triplet"]
            row["unknown_B_interval"] = 0
            row["B_stop"] = stop(seq, b, 129)
            if b >= 10:
                win, m, f, cls = context(seq, b)
                row.update(
                    B_context=win,
                    B_minus3=m,
                    B_plus4=f,
                    B_class=cls if row["B_aligned_triplet"] == "ATG" else "no_ATG",
                )
    row["B_fixed_triplet"] = seq[23:26]
    row["fixed_context"], _, _, cls = context(seq, 23)
    row["fixed_class"] = cls if row["B_fixed_triplet"] == "ATG" else "no_ATG"
    row["nearby_ATGs"] = " ".join(
        str(i - 129) for i in range(129) if seq[i : i + 3] == "ATG"
    )
    row["upstream_bases"] = max(row["upstream_bases"], 129)
    row["unknown_upstream"] = 0
write("intervals", "assembly version status sha256 source", intervals)
print("Interval checks", Counter(r["status"] for r in intervals))
write("species", species_fields, rows)
strict = [
    r
    for r in rows
    if r["B_aligned_triplet"] == "ATG"
    and r["unknown_B_interval"] == 0
    and r["B_context"]
]
write("strict", species_fields, strict)
summary = []
for k in ("ape", "other_primate", "other_mammal"):
    sel = [r for r in rows if r["group"] == k]
    print(k, len(sel), Counter((r["A_class"], r["B_class"]) for r in sel))
    comp = [r for r in strict if r["group"] == k]
    print(
        "strict",
        len(comp),
        "identical",
        sum(
            (r["A_context"], r["B_context"])
            == ("CGCTGGGGCCATGCAGT", "AGCATTGCGGATGCGGC")
            for r in comp
        ),
    )
    print("stops 106", Counter(r["B_stop"] for r in comp if r["B_distance"] == 106))
    for locus in ["A", "B", "fixed"]:
        co = Counter(r[locus + "_class"] for r in sel)
        summary.append(
            dict(
                group=k,
                locus=locus,
                total=len(sel),
                **{
                    q: co[q]
                    for q in ["both", "minus3", "plus4", "neither", "no_ATG", "missing"]
                },
            )
        )
write("summary", "group locus total both minus3 plus4 neither no_ATG missing", summary)
