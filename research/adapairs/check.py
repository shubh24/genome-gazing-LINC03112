"""E126 checks using only the public, aggregate and site tables in Git."""
from collections import Counter
from pathlib import Path
import csv
from model import BASE, read, URL, MD5, SHA
from effect import sites, effects, summary, rare, B


def previous(name):
    with (BASE.parent/"arattarget"/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def verify():
    if not __debug__:raise SystemExit("Run without -O")
    data,cds=read("sources")
    assert (cds["md5"],cds["sha256"],cds["url"])==(MD5,SHA,URL)
    assert data["md5"]==previous("sources")[0]["digest"]
    tags={int(x["tag"]):int(x["offset"]) for x in previous("calibration")
          if x["subset"]=="full" and x["pass"]=="1"}
    assert tags=={38:15,39:15}
    mm=(BASE.parent/"mouse/window.txt").read_text().strip()
    assert len(mm)==8000 and mm[3102:3111]=="GACGTGGAC"
    cut=[r for r in previous("codons") if int(r["codon"]) in (35,36,37)]
    assert "".join(r["rat_triplet"] for r in cut)=="GACGCGGAC"
    assert "".join(r["human_triplet"] for r in cut)=="GATGTGGAC"
    assert sum(int(r["n"]) for r in read("selection") if r["stage"]=="filter")==73715
    assert sum(int(r["exact"]) for r in read("mapping"))==1663896
    for r in read("mapping"):
        assert int(r["tagged"])==sum(int(r[k]) for k in ("invalid_insert","other_or_ambiguous","wrong_last","exact"))
    for length in ("30","31"):
        for part in ("body","near_stop"):
            frame=[r for r in read("calibration") if r["length"]==length and r["region"]==part]
            for col in ("raw","labels","positions"):
                # The first-base frame has the largest rate, even after edge adjustment.
                scores={r["frame"]:int(r[col])/int(r["possible"]) for r in frame}
                assert max(scores,key=scores.get)=="0"
    records=list(sites())
    assert Counter(r["x"] for r in records)=={0:24308,1:25991}
    assert all(r["r30"]>=r["u30"]>=0 and r["r31"]>=r["u31"]>=0 for r in records)
    assert len({(r["gene"],r["position"]) for r in records})==len(records)
    models=effects(records)
    assert [[str(x) for x in r] for r in rare(records)]==[list(r.values()) for r in read("contexts")]
    saved={r["model"]:r for r in read("effects")}
    for name,r in saved.items():
        v,genes=summary(name,models[name])
        assert list(r.values())[:len(v)]==list(map(str,v)),name
        if r["ratio"]:
            assert int(r["draws"])==B and int(r["empty"])+int(r["infinite"])<=B
    assert list(read("other_P")[2].values())[1:]==list(saved["raw"].values())[1:16]
    keep={(int(r["gene"]),r["P"]):list(map(int,list(r.values())[2:])) for r in read("paired")}
    assert keep=={k:v for k,v in models["raw"].items() if v[0] and v[1]}
    assert len(keep)==7840 and len({k[0] for k in keep})==6664
    assert list(map(sum,zip(*keep.values())))==[16738,17478,3196,4058]
    assert float(saved["raw"]["ratio"])==0.7885756
    assert (saved["raw"]["lower"],saved["raw"]["upper"])==("0.7008349","0.8861211")
    assert saved["GAC_GNG_GAC"]["genes"]=="2" and saved["GAC_GNG_GAC"]["ratio"]==""
    assert saved["DxD"]["informative_genes"]=="22"
    assert saved["rat_vs_human_triples"]["genes"]=="1" and saved["rat_vs_human_triples"]["ratio"]==""
    for r in read("same_next"):
        assert float(r['lower'])<float(r['ratio'])<float(r['upper'])
    # Built-in arithmetic controls. Keep zero-read genes. Omit an unpaired gene.
    test={(1,"GAC"):[2,1,4,2],(2,"GAT"):[2,2,0,0],(3,"GAT"):[4,0,30,0]}
    s,g=summary("test",test)
    assert len(g)==2 and s[10]==1
    print("E126 checked 50,299 sites, 7,840 paired gene and codon groups and the saved ratios.")


if __name__=="__main__":verify()
