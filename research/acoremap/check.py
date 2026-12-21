"""Offline checks. No network or raw genome files are required."""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

from source import HERE, ROOT, PANEL, PROTEIN, REF, read, restore, sha, changes, CODE, TREE470_SHA
from compare import get_records, run, min_changes
from extras import supplementary
from chart import render
from hare import MD5

if not __debug__:
    raise SystemExit("Run Python without -O")


def files(name):
    return read(HERE / (name + ".csv"))


def check():
    inputs = {r["name"]:r for r in files("sources")}
    for name,r in inputs.items():
        if r["source"]=="repository":
            assert sha((ROOT/name).read_bytes()) == r["sha256"], name
    assert inputs["tree470"]["sha256"]==TREE470_SHA
    for r in read(PANEL/"sources.csv"):
        assert inputs[r["name"]]==r
    assert len(files("records"))==395
    assert sum(int(r["assembly_rows"]) for r in files("exclusions"))==958
    assert len(files("duplicates"))==49
    all_others,rows,groups,panels,old = get_records()
    assert len({r.genus for r in rows})==162 and len(all_others)==333
    assert len({r.dna for r in rows})==111 and len({r.amino for r in rows})==12
    assert Counter(r.species for r in rows if r.amino[18:37]!=PROTEIN[18:37])=={"Lepus_americanus":1}
    assert sum(r.amino==PROTEIN for r in rows)==280
    assert sum(r.dna[54:111]!=REF[54:111] and r.amino[18:37]==PROTEIN[18:37] for r in rows)==249
    assert sum(r.dna[54:111]==REF[54:111] for r in rows)==73
    assert sum(int(r["changed"])==0 for r in files("sites"))==30
    assert {r["position"] for r in files("sites") if r["position"] in ("33","38","40") and r["changed"]=="0"}=={"33","38","40"}
    assert sum(int(r["same_peptide_as_E073"]=="1") for r in files("other_records") if r["source"]=="E074")==24
    assert files("rodents")[1]["same19_37"]=="323"
    assert min_changes((("a","b"),("c","d")),dict(a="Q",b="Q",c="V",d="V"))==1
    assert min_changes((("a","c"),("b","d")),dict(a="Q",b="Q",c="V",d="V"))==2
    assert files("sectors")[0]["at_most_same"]=="3234"
    assert files("null")[0]["any_at_most"]=="3531"
    assert files("face")[0]["at_least"]=="10309"
    assert files("face")[-1]["at_least"]=="0"
    assert files("face")[-2]["amplitude"]=="0.0"

    # Recompute all derived panel tables and figure without editing saved results.
    with TemporaryDirectory() as tmp:
        out=Path(tmp)
        run(out)
        supplementary(out)
        render(out)
        for path in sorted(out.iterdir()):
            assert path.read_bytes()==(HERE/path.name).read_bytes(),path.name
    ET.parse(HERE / "positions.svg")

    # Confirm the hare records against both the panel and the independent scans.
    hashes={r["file"]:r for r in files("hare_sources")}
    assert hashes["hare.fna.gz"]["md5_NCBI"]==MD5
    assert hashes["hare.fna.gz"]["sha256"]=="b9e8ae8c84e357a3e8b87b4823756a73050fd64959054d32fb78142b8ec98b95"
    old_dna,=[r.dna for r in rows if r.species=="Lepus_americanus"]
    sites = files("hare_sites")
    assert len(sites)==4
    for r in sites:
        x=restore(r["triplet_changes"])
        assert sha(x.encode())==r["sha256"]
        assert sum(a!=b for a,b in zip(x,REF))==int(r["differences_human"])
        assert sum(a!=b for a,b in zip(x,old_dna))==int(r["differences_2019"])
        assert int(r["right1"])-int(r["left1"])==128
        assert r["start"]==x[:3] and r["stop"]==x[-3:]
        p="".join(CODE[x[k:k+3]] for k in range(0,126,3))
        assert changes(PROTEIN,p)==r["aa_changes"]
    counts=files("hare_counts")
    assert sum(int(r["count"]) for r in counts)==107
    assert Counter(min(int(r["differences_human"]),int(r["differences_2019"])) for r in sites)=={
        int(r["mismatches_nearest"]):int(r["count"]) for r in counts if int(r["mismatches_nearest"])<=20}
    assert len(files("hare_controls"))==5
    scaffolds=[r for r in files("hare_scaffolds") if r["set"]=="reference"]
    assert len(scaffolds)==312
    assert sum(int(r["bases"]) for r in scaffolds)==2752826553
    assert sum(int(r["continuous42"]) for r in scaffolds)==1001272854
    assert sum(int(r["start_stop"]) for r in scaffolds)==596536
    assert sorted(int(r["best_match"]) for r in scaffolds)[-3:]==[15,33,33]
    top=[r for r in files("hare_predictions") if r["set"]=="reference"]
    same=[r for r in sites if r["differences_2019"]=="0"]
    assert len(top)==len(same)==2
    for p,v in zip(top,same):
        assert p["accession"]==v["accession"] and p["changes"]==v["aa_changes"]
        assert p["strand"]==v["strand"] and p["start_stop"]=="1"
        assert int(p["left1"])-int(v["left1"])==3*(p["strand"]=="-")
        assert int(v["right1"])-int(p["right1"])==3*(p["strand"]=="+")
    print("E117 checked 395 assembly records, 323 test species, two rodent additions and the hare summaries.")


if __name__=="__main__":
    check()
