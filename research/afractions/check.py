"""Check the aggregate tables without network access or the source spectra."""
import csv
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def table(name):
    with (ROOT / f"{name}.csv").open() as source:
        return list(csv.DictReader(source))


def total(rows, column):
    return sum(int(r[column]) for r in rows)


def main():
    source, = table("source")
    assert source["sha256"] == "df42c5f0b316487e74b0a9c684a3a3f2752445e4ec314aa94fabaaff33f7a79a"
    assert int(source["zip_crc32"]) == 404377822
    coverage = {r["group"]: r for r in table("coverage")}
    for r in coverage.values():
        assert int(r["scans"]) == int(r["usable"]) + int(r["excluded"])
        assert r["other_mode"] == "0"
    for column in ("scans", "usable", "identified", "excluded", "files"):
        assert total([coverage[i] for i in "1234567"], column) == int(coverage["all"][column])
    assert [int(coverage["all"][i]) for i in ("scans","usable","identified","files")] == [3922726,3693166,1986236,70]
    assert int(coverage["repeat"]["scans"]) == 50741
    forms = {r["form"]:r for r in table("forms")}
    sequence = "MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI"
    parts = {"A_start": sequence[:10], "A_core":sequence[10:34], "A_end":sequence[34:],
             "A_start_core": sequence[:34], "A_core_end":sequence[10:]}
    masses = dict(zip(parts, [1102.605631,2908.742059,929.3548956,3993.3371253,3820.08639]))
    assert len(forms) == 36
    for r in forms.values():
        g = r["target"]
        if g in parts:
            assert r["sequence"] == parts[g]
            m = masses[g] + int(r["oxidized"])*15.99491462 + int(r["acetylated"])*42.01056468
            assert abs(float(r["neutral_Da"])-m) < 0.000001
    results = {(r["screen"],r["fraction"],r["target"]):r for r in table("precursors")}
    byform = table("by_form")
    for (screen, f, g),r in results.items():
        assert int(r["mass_hits"]) == sum(int(r[k]) for k in ("same","other","unassigned"))
        if screen == "full" and f.isdigit():
            group = [item for item in byform if item["fraction"] == f and
                     (forms[item["form"]]["target"] in parts if g=="A_all" else forms[item["form"]]["target"]==g)]
            for k in ("same","other","unassigned"):
                assert total(group,k)==int(r[k])
        if f == "all":
            for k in ("mass_hits","same","other","unassigned"):
                assert total([results[screen,x,g] for x in "1234567"],k) == int(r[k])
    for screen,value in [("full",642),("study45",604),("full20",2088),("plus_isotope",259)]:
        assert int(results[screen,"all","A_all"]["mass_hits"]) == value
        assert results[screen,"all","A_all"]["same"] == "0"
    assert total(table("alternatives"),"scans") == 642
    for target,count in [("UQCR11",19),("TOMM7",1),("GAPDH",2616),("LDHA",632)]:
        assert int(results["full","all",target]["same"]) == count
    for r in table("paired"):
        assert sum(int(r[k]) for k in ("pellet_only","soluble_only","both","neither")) == 10
        for part, k in [("3","pellet_only"), ("7","soluble_only")]:
            col = "brains" if r["status"]=="any" else r["status"]+"_brains"
            assert int(r[k])+int(r["both"]) == int(results["full",part,r["target"]][col])
    assert total(table("queries"),"returned") == 172
    assert len(table("study_leads")) == 36 and total(table("study_leads"),"considered_in_detail") == 7
    actin = table("actin")
    assert len(actin[1]["genes"].split()) == 6
    assert abs(float(actin[0]["neutral_Da"])-float(actin[1]["neutral_Da"])) < 0.000001
    assert total([r for r in table("alternatives") if r["assigned_sequence"] == "EITALAPSTMK"], "scans")==183
    sources = table("proxi_sources")
    assert Counter(r["priority"] for r in sources)=={"0":5, "1":21, "2":5, "3":87}
    assert all(r["access"]=="read" and int(r["peaks"])>0 and len(r["sha256"])==64 for r in sources)
    scores = table("proxi_scores")
    assert len(scores)==236
    for top in ["50","100"]:
        subset=[r for r in scores if r["top"]==top]
        assert {r["index"] for r in subset} == {str(i) for i in range(118)}
        for r in subset:
            assert int(r["passes"]) == int(int(r["breaks"])>=5 and int(r["breaks"])*5 >= int(r["positions"])*3 and float(r["intensity"])>=.15)
            assert r["agrees"] == sources[int(r["index"])]["agrees"]
        a=[r for r in subset if r["target"].startswith("A_")]
        controls=[r for r in subset if r["assignment"]=="same"]
        assert len(a)==106 and total(a,"passes")==0 and total(a,"agrees")==89
        assert Counter(r["fraction"] for r in a if r["assignment"]=="unassigned" and r["target"]=="A_start")=={"3":44,"7":46}
        assert sum(r["assignment"]=="unassigned" for r in a)==95
        assert max(int(r["breaks"]) for r in a if r["target"]=="A_start")==3
        assert max(int(r["breaks"]) for r in a if r["target"]=="A_start_core")== (0 if top=="50" else 3)
        assert len(controls)==12 and total(controls,"passes")==11
        assert Counter(r["target"] for r in controls if r["passes"]=="1")=={"UQCR11":8,"GAPDH":1,"LDHA":2}
        candidates = [r for r in a if r["assignment"]=="unassigned" and r["alt_pass"]=="1"]
        assert len(candidates)==(5 if top=="50" else 0)
        assert all(r["alt_peptide"]=="EITALAPSTMK" for r in candidates)
    integrity = {r["fraction"]:r for r in table("integrity")}
    assert integrity["3"]["verified"]=="0" and integrity["7"]["verified"]=="1"
    for fraction, record in integrity.items():
        assert int(record["verified"])==int(record["expected_sha1"]==record["actual_sha1"])
        offset=0
        for block in table("chunks"):
            if block["fraction"]==fraction:
                assert int(block["first_byte"])==offset and len(block["sha256"])==64
                offset+=int(block["size"])
        assert offset==int(record["bytes"])
    assert Counter(r["test"] for r in table("probes"))=={"boundary":39,"block":16}
    assert total(table("probes"),"equal")==55
    assert len(table("pair_sources"))==9 and all(r["fraction"]=="7" for r in table("pair_sources"))
    assert table("pair_files")[0]["sha256"]==integrity["7"]["sha256"]
    reference={(r["index"],r["top"]):r for r in scores}
    pair=table("pair_scores")
    assert len(pair)==2*total(table("pair_files"),"scans")
    assert len(table("pair_sources"))*2==len(pair)
    for r in pair:
        other=reference[r["index"],r["top"]]
        assert all(r[k]==other[k] for k in ["fraction","target","breaks","passes","alt_pass"])
    print("Verified coverage, mass matches, study leads, 118 public spectra and local scan checks.")


if __name__ == "__main__":
    main()
