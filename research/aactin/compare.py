"""Compare spectra against all three explanations with the E102 score."""
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

from acquire import BASE, decode, usi_of
from scan import AC, H, ISO, W, write
from score import AA, fit, shuffled

MODELS = {
    "A": ("mQSLISPVTK", 1),
    "actin": ("EITALAPSTMK", 0),
    "ELLAVPDNYK": ("ELLAVPDNYK", 0),
}
MODES = {"main": (50, 2), "wide": (100, 6), "charge1": (50, 1)}


def neutral(model):
    word, acetyl = MODELS[model]
    return W + acetyl * AC + sum(AA[c] for c in word)


def instance(p, job, previous):
    ix=job["index"]
    path=p/"proxi"/f"{ix:03d}.json"
    payload=path.read_bytes()
    rec=decode(payload,usi_of(job["key"],job["scan"]))
    attrs={v["name"]:v.get("value") for v in rec["attributes"]}
    measured=float(attrs["selected ion m/z"])
    charge=int(attrs.get("charge state") or 0)
    scan=attrs.get("scan number")
    scan_check="absent" if scan is None else ("same" if int(scan)==job["scan"] else "different")
    assert scan_check!="different"
    assert int(attrs["ms level"])==2
    rt_delta=float(attrs["scan start time"])-60*job["rt"]
    peaks=list(zip(rec["mzs"],rec["intensities"]))
    z=job["z"]
    diff=(measured-H)*z-job["mass"]
    shift=min(range(-2,3),key=lambda j:abs(diff-j*ISO))
    offset=(diff-shift*ISO)/z
    match_charge=int(z==charge)
    match_mz=int(abs(offset)<=.025)
    agree=match_charge*match_mz
    sha=hashlib.sha256(payload).hexdigest()
    prior=job["e102"]
    exact=int(previous[str(prior)]["sha256"]==sha) if prior!="" else ""
    if prior!="":
        old=previous[str(prior)]
        assert old["form"]=="18" and int(old["fraction"])==job["fraction"]
    metadata=[ix,job["fraction"],job["class"],prior,z,charge,scan_check,round(measured,7),
              round(job["mass"],7),round(diff,7),shift,round(offset,7),match_charge,
              match_mz,agree,len(peaks),sha,exact,round(rt_delta,6)]
    return sorted(peaks,key=lambda e:-e[1]),metadata,agree


def inspect(job, peaks, agreement, mode, decoys):
    limit, high=MODES[mode]
    retained=sorted(peaks[:limit])
    z=job["z"] if mode!="charge1" else 2
    scores={k:fit(s,ac,retained,z,high) for k,(s,ac) in MODELS.items()}
    result=[]
    for model,(score,n,intensity,passed,ions) in scores.items():
        other=max(v[0] for k,v in scores.items() if k!=model)
        wins=int(score>other)
        relaxed=int(n>=4 and intensity>=0.10)
        margin=score-other
        ppm=(job["mass"]/neutral(model)-1)*1e6
        tail=""
        if model=="A" and mode=="main" and z>=2:
            beats=sum(fit(s,1,retained,z,high)[0]>=score for s in decoys)
            tail=(1+beats)/(len(decoys)+1)
        result.append([job["index"],mode,job["fraction"],job["class"],job["z"],agreement,model,
                       round(ppm,5),n,len(MODELS[model][0])-1,round(intensity,7),round(score,7),
                       round(margin,7),wins,passed,relaxed,tail,ions])
    return result


def summarize():
    with open("scores.csv") as f:
        rows=list(csv.DictReader(f))
    counts=[]
    for mode in MODES:
        for subset in ("all","eligible","agrees"):
            for assigned in [*list(MODELS)[1:],"unassigned","all"]:
                for model in MODELS:
                    chosen=[r for r in rows if r["mode"]==mode and r["model"]==model and
                            (r["assignment"]==assigned or assigned=="all") and
                            (subset=="all" or (int(r["charge"])>=2 and
                                               (subset=="eligible" or r["agrees"]=="1")))]
                    if not chosen:continue
                    values=[sum(int(r[k]) for r in chosen) for k in ("passes","relaxed","wins")]
                    win_pass=sum(r["wins"]=="1" and r["passes"]=="1" for r in chosen)
                    win_relax=sum(r["wins"]=="1" and r["relaxed"]=="1" for r in chosen)
                    counts.append([mode,subset,assigned,model,len(chosen),*values,win_pass,win_relax])
    write("counts","mode subset assignment model tested passes relaxed wins pass_and_win relaxed_and_win",counts)
    candidates=[r for r in rows if r["mode"]=="main" and r["model"]=="A" and int(r["charge"])>=2]
    table=[]
    for group in ["actin","ELLAVPDNYK","unassigned"]:
        chosen=sorted((r for r in candidates if r["assignment"]==group),
                      key=lambda r:(-float(r["score"]),int(r["index"])))[:5]
        for rank,r in enumerate(chosen,1):
            act,ell=[x for x in rows if x["mode"]=="main" and x["index"]==r["index"] and x["model"]!="A"]
            table.append([group,rank,r["index"],r["agrees"],r["breaks"],r["intensity"],r["score"],
                          act["score"],ell["score"],r["shuffle_tail"],r["ions"]])
    write("candidates","assignment rank index agrees breaks intensity A_score actin_score ELLAVPDNYK_score shuffle_tail ions",table)


def run(p):
    previous={r["index"]:r for r in csv.DictReader(open(BASE/"proxi_sources.csv"))}
    jobs=json.loads((p/"jobs.json").read_text())
    assert len(jobs)==299
    decoys=shuffled(MODELS["A"][0])
    assert len(decoys)==499
    meta=[]
    data=[]
    missing=[]
    for job in jobs:
        if not (p/"proxi"/f"{job['index']:03d}.json").exists():
            missing.append([job["index"],job["fraction"],job["class"],job["z"]])
            continue
        peaks,entry,agree=instance(p,job,previous)
        meta.append(entry)
        for mode in MODES:
            if mode=="charge1" and job["z"]!=1:
                continue
            data.extend(inspect(job,peaks,agree,mode,decoys))
    write("missing","index fraction assignment charge",missing)
    write("spectra","index fraction assignment e102 charge recorded_charge scan_check selected_mz neutral_Da neutral_delta_Da isotope_step offset_Th charge_matches mz_matches agrees peaks sha256 e102_bytes_same rt_delta_seconds",meta)
    write("scores","index mode fraction assignment charge agrees model precursor_ppm breaks positions intensity score margin wins passes relaxed shuffle_tail ions",data)
    print(len(meta),"spectra,",len(missing),"missing",flush=True)
    summarize()


if __name__=="__main__":
    run(Path(sys.argv[1]))
