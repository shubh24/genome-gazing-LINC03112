"""Interpret E111 scores with the original scan times in E114."""
from pathlib import Path
from statistics import median
import sys
import json
from additional import table
from scan import write

TROOT=Path(__file__).resolve().parent.parent/"aretention"


def stage(t):
    v=float(t["scan_min"])
    if 0<=v<=170:return "separation"
    if 186<=v<=200:return "return"
    raise ValueError(v)


def run(p):
    times={r["index"]:r for r in table(TROOT/"times.csv")}
    jobs=json.loads((p/"jobs.json").read_text())
    scores=table("scores.csv")
    for r in jobs:
        match=times[str(r["index"])]
        assert abs(r["rt"]-float(match["scan_min"]))<0.00001
        assert r["class"]==match["group"]
        assert int(match["charge"])==r["z"]
    rows=[]
    for phase in ["separation","return"]:
        for mode in ["main","wide"]:
            for group in ["actin","ELLAVPDNYK","unassigned"]:
                for model in ["A","actin","ELLAVPDNYK"]:
                    subset=[r for r in scores if r["assignment"]==group and
                            r["model"]==model and r["mode"]==mode and stage(times[r["index"]])==phase]
                    if not subset:continue
                    def items(test):
                        return sum(test(r) for r in subset)
                    def units(where):
                        runs=set(jobs[int(r["index"])]["key"] for r in subset if where(r))
                        return len(runs),len(set(k[-2] for k in runs))
                    def value(r,k):
                        return int(r[k])
                    def strict(r):
                        return value(r,"charge")>=2 and value(r,"agrees")
                    rows.append([phase,mode,group,model,len(subset),*units(lambda r:True),
                                 items(lambda r:value(r,"charge")>=2),items(strict),
                                 items(lambda r:value(r,"passes")),items(lambda r:value(r,"relaxed")),
                                 items(lambda r:value(r,"wins")),items(lambda r:strict(r) and value(r,"passes")),
                                 *units(lambda r:value(r,"passes")),
                                 median(int(r["breaks"]) for r in subset),round(median(float(r["intensity"]) for r in subset),6)])
    write("phases","phase mode assignment model scans runs brains eligible strict passes relaxed wins strict_pass pass_runs pass_brains median_cuts median_intensity",rows)
    focus=[]
    broad={(r["index"],r["mode"]):r for r in table("broader.csv")}
    for idx in [22,29,101,49,57,174]:
        for mode in ["main","wide"]:
            ref=broad.get((str(idx),mode))
            if not ref:continue
            t=times[str(idx)]
            sub=[r for r in scores if r["index"]==str(idx) and r["mode"]==mode]
            assert len(sub)==3 and all(r["assignment"]=="unassigned" for r in sub)
            a,actin,other=sub
            focus.append([idx,mode,t["aligned_min"],a["agrees"],a["breaks"],a["intensity"],a["score"],
                          actin["score"],other["score"],ref["best_sequence"],ref["score"],ref["passes"],
                          ref["passing_sequences"],a["ions"]])
    write("outliers","index mode aligned_min agrees A_breaks A_intensity A_score actin_score ELLAVPDNYK_score best_other other_score reference_passes passing_sequences A_ions",focus)


if __name__=="__main__":
    run(Path(sys.argv[1]))
