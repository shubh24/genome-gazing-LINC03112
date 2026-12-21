"""Extend the three-way comparison to the E115 study-condition candidate list."""
import csv
import json
from collections import Counter
from pathlib import Path
import sys

from compare import BASE, MODES, MODELS, decode, fit, usi_of
from scan import RES, W, write


def table(file):
    with open(file) as f:
        return list(csv.DictReader(f))


def run(p):
    broader = table(BASE.parent / "atwins/candidates.csv")
    reference = {}
    for row in broader:
        if (row["target"], row["eligible"], row["condition"]) != ("A_AcOx","1","study"):
            continue
        seq = row["sequence"]
        reference[seq] = (W+sum(RES[c] for c in seq), int(row["exact"]))
    assert len(reference)==85 and sum(exact for _,exact in reference.values())==10
    assert all(word in reference for word in ("EITALAPSTMK","ELLAVPDNYK"))
    manifest=json.loads((p/"jobs.json").read_text())
    available={int(row["index"]) for row in table("spectra.csv")}
    extra=[]
    for r in manifest:
        idx=r["index"]
        if idx not in available or r["z"] < 2:continue
        path=p/"proxi"/f"{idx:03d}.json"
        rec=decode(path.read_bytes(),usi_of(r["key"],r["scan"]))
        peaks=sorted(zip(rec["mzs"],rec["intensities"]),key=lambda v:-v[1])
        compared={s:exact for s,(mass,exact) in reference.items() if abs(r["mass"]/mass-1)<=5e-6}
        for mode in ["main","wide"]:
            top,high=MODES[mode]
            selected=sorted(peaks[:top])
            a=fit(*MODELS["A"],selected,r["z"],high)
            evaluated={s:fit(s,0,selected,r["z"],high) for s in compared}
            best=max(evaluated,key=lambda s:(evaluated[s][0],s))
            exact=max((s for s in evaluated if compared[s]),key=lambda s:(evaluated[s][0],s))
            passing=[s for s in sorted(evaluated) if evaluated[s][3]]
            extra.append([idx,mode,r["class"],len(compared),best,round(evaluated[best][0],7),exact,
                          round(evaluated[exact][0],7),round(a[0],7),int(a[0]>evaluated[best][0]),len(passing),
                          " ".join(passing)])
    write("broader","index mode assignment tested best_sequence score best_exact exact_score A_score A_wins passes passing_sequences",extra)
    prior={(r["index"],r["top"]):r for r in table(BASE/"proxi_scores.csv") if r["form"]=="18"}
    links={r["index"]:r["e102"] for r in table("spectra.csv") if r["e102"]}
    scores=table("scores.csv")
    recheck=[]
    timing=[]
    for r in scores:
        ix=r["index"]
        if r["model"]=="A" and r["mode"]!="charge1" and ix in links:
            prev=prior[links[ix],str(MODES[r["mode"]][0])]
            assert r["charge"]==prev["charge"] and r["fraction"]==prev["fraction"]
            recheck.append([ix,links[ix],r["mode"],r["assignment"],
                            int(r["agrees"]==prev["agrees"]),int(r["breaks"]==prev["breaks"]),
                            int(r["passes"]==prev["passes"]),int(r["ions"]==prev["ions"]),
                            round(float(r["intensity"])-float(prev["intensity"]),7)])
        if int(ix) in (22,29,49,57,101,174):
            assert r["assignment"]=="unassigned"
            timing.append([ix,r["mode"],r["model"],r["agrees"],r["breaks"],r["intensity"],r["passes"],r["ions"]])
    write("overlap","index e102 mode assignment same_agreement same_breaks same_pass same_ions intensity_delta",recheck)
    write("timing","index mode model agrees breaks intensity passes ions",timing)
    rows=[]
    for group in ["all","actin","ELLAVPDNYK","unassigned"]:
        subset=[r for r in manifest if r["class"]==group or group=="all"]
        by_z=Counter(r["z"] for r in subset)
        rows.append([group,len(subset),len(set(r["key"][-2] for r in subset)),
                     len(set(r["key"] for r in subset)),*[by_z[j] for j in (1,2,3)],
                     sum(r["e102"]!="" for r in subset)])
    write("selection","assignment scans brains runs charge1 charge2 charge3 e102",rows)


if __name__=="__main__":
    run(Path(sys.argv[1]))
