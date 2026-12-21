"""Compute within-gene rate ratios and gene bootstrap intervals for E126."""
from __future__ import annotations
from collections import Counter,defaultdict
import math,subprocess,sys
from pathlib import Path
from model import BASE, CODE, write, read
SEED=126959
B=4000
SHIFTS=['m5','m4','m3','m2','m1','raw','p1','p2','p3','p4','p5']
HEADER=('model strata genes informative_genes DA_sites DV_sites DA_reads DV_reads '
        'weighted_DA weighted_DV ratio no_one_gene_min no_one_gene_max '
        'cluster_se_log lower_approx upper_approx')
BOOT='draws empty infinite lower upper'


def fmt(x):
    return round(x,7) if math.isfinite(x) else ""


def pool(counts):
    genes=defaultdict(lambda:[0.,0.])
    ns=0
    totals=[0]*4
    for (gene,context),row in sorted(counts.items()):
        a,b,x,y=row
        if not a or not b: continue
        ns+=1
        for j,z in enumerate(row): totals[j]+=z
        genes[gene][0]+=x*b/(a+b)
        genes[gene][1]+=y*a/(a+b)
    return ns,totals,genes


def summary(name,counts):
    ns,totals,genes=pool(counts)
    n=len(genes)
    pos=sum(bool(x+y) for x,y in genes.values())
    u=sum(x for x,y in genes.values())
    v=sum(y for x,y in genes.values())
    ratio,lo,hi,se,L,U=[""]*6
    if u and v:
        ratio=fmt(u/v)
        if n>1:
            rest=[(u-x)/(v-y) for x,y in genes.values() if v-y>1e-9]
            if rest:lo,hi=fmt(min(rest)),fmt(max(rest))
            s=math.sqrt(n/(n-1)*sum((x/u-y/v)**2 for x,y in genes.values()))
            se,L,U=fmt(s),fmt(u/v*math.exp(-1.96*s)),fmt(u/v*math.exp(1.96*s))
    return [name,ns,n,pos,*totals,fmt(u),fmt(v),ratio,lo,hi,se,L,U],genes


def bootstrap(proc,genes):
    n=len(genes)
    if not n:return [0,"","","",""]
    data=f"{n} {B} {SEED}\n"+"".join(f"{x} {y}\n" for x,y in genes.values())
    proc.stdin.write(data)
    proc.stdin.flush()
    empty,inf,lo,hi=proc.stdout.readline().split()
    return [B,int(empty),int(inf),fmt(float(lo)),fmt(float(hi))]


def sites():
    for arm,pair in enumerate(("DA","DV")):
        for r in read("sites_"+pair):
            for k in ("gene","position","r30","r31","u30","u31","frame1","frame2",*SHIFTS):
                if k!="raw": r[k]=int(r[k])
            assert CODE[r["P"]]=="D" and CODE[r["next"]]==pair[1]
            r["raw"]=r["r30"]+r["r31"]
            r["labels"]=r["u30"]+r["u31"]
            r["occupied"]=int(r["r30"]>0)+int(r["r31"]>0)
            r["any_frame"]=r["raw"]+r["frame1"]+r["frame2"]
            r["flanks"]=sum(r[q] for q in SHIFTS)-r["raw"]
            r["window"]=r["flanks"]+r["raw"]
            r["after_aa"]=CODE[r["after"]]
            r["x"]=arm
            yield r


def effects(records):
    counts=defaultdict(lambda:defaultdict(lambda:[0,0,0,0]))
    for r in records:
        k=r["x"]
        g=r["gene"]
        d=r["P"]
        a=r["next"]
        left=r["previous"]
        right=r["after_aa"]
        pre="GCG" if k==0 else "GTG"
        paired="GAC" if k==0 else "GAT"
        def add(model,context=d,outcome='raw',exposure=1):
            row=counts[model][g,context]
            row[k]+=exposure
            row[k+2]+=r[outcome]
        for name in ("raw","labels","occupied","r30","r31","u30","u31","frame1","frame2","any_frame",*SHIFTS[:5],*SHIFTS[6:]):
            add(name,outcome=name)
        add("flanks",outcome="flanks",exposure=10)
        add("central_vs_local",exposure=r['window'])
        add("gene_only",context="all")
        add(d)
        add("third_base",d+a[2])
        add("last_"+a[2])
        add("previous_aa",d+left)
        add("after_aa",d+right)
        add("both_aa",d+left+right)
        if right=="D":
            add("DxD")
            add("DxD_same_next",d+r["after"])
            if r["after"]=="GAC":add("DxGAC")
        if a==pre:
            add(d+"_"+pre[0]+"NG")
            if right=="D": add("DxD_GNG")
            if d==paired:
                add("rat_vs_human_codons","cross")
                if r['after']=="GAC":add("rat_vs_human_triples","cross")
                if r['after']=="GAC" and left=="R" and r["plus3"]=="C":
                    add("R_rat_vs_human_triples_C","cross")
            if d=="GAC" and r["after"]=="GAC":add("GAC_GNG_GAC")
    return counts


def rare(records):
    for name in ("all","DxD","GAC_GNG","GAT_GNG","GAC_GNG_GAC","rat_vs_human_codons","rat_vs_human_triples","R_rat_vs_human_triples_C"):
        for i,pair in enumerate(("DA","DV")):
            d="GAC" if not i else "GAT"
            n="GCG" if not i else "GTG"
            saved=[]
            for r in records:
                if r['x']!=i:continue
                a=r["P"]==d and r["next"]==n
                b=a and r['after']=='GAC'
                keep={"all":True,"DxD":r["after_aa"]=="D",
                      "GAC_GNG":r["P"]=="GAC" and r["next"]==n,
                      "GAT_GNG":r["P"]=="GAT" and r["next"]==n,
                      "GAC_GNG_GAC":r["P"]=="GAC" and r["next"]==n and r["after"]=="GAC",
                      "rat_vs_human_codons":a,"rat_vs_human_triples":b,
                      "R_rat_vs_human_triples_C":b and r["previous"]=="R" and r["plus3"]=="C"}[name]
                if keep:saved.append(r)
            yield [name,pair,len(saved),len({r["gene"] for r in saved}),sum(r["raw"] for r in saved),
                   sum(r["labels"] for r in saved),sum(bool(r["raw"]) for r in saved),sum(r["flanks"] for r in saved),sum(bool(r["flanks"]) for r in saved),sum(r["frame1"]+r["frame2"] for r in saved)]


def go(work):
    records=list(sites())
    models=effects(records)
    write('contexts','model pair sites genes raw labels covered_sites flank_reads sites_with_flanks other_frames',rare(records))
    write('paired','gene P DA_sites DV_sites DA_reads DV_reads',
          [[g,c,*rows] for (g,c),rows in sorted(models['raw'].items()) if rows[0] and rows[1]])
    results=[]
    with subprocess.Popen([work/'resample'],text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
        for name in [*models,"R_rat_vs_human_triples_C"]:
            if name in {v[0] for v in results}:continue
            summary_row,genes=summary(name,models[name])
            boot=bootstrap(proc,genes) if summary_row[10]!="" else [0,"","","",""]
            results.append(summary_row+boot)
            print(name,summary_row[2],summary_row[10],boot[-2:],flush=True)
        contrasts=[]
        for same in ("GCG","GTG"):
            contrast=defaultdict(lambda:[0,0,0,0])
            for v in records:
                if v["next"]!=same:continue
                j=int(v["P"]=="GAT")
                contrast[v["gene"],same][j]+=1
                contrast[v["gene"],same][2+j]+=v["raw"]
            sr,genes=summary(same,contrast)
            contrasts.append(sr+bootstrap(proc,genes))
        write("same_next",HEADER.replace("DA","GAC").replace("DV","GAT")+" "+BOOT,contrasts)
        proc.stdin.close()
    assert proc.returncode==0
    write("effects",HEADER+" "+BOOT,results)
    other=defaultdict(dict)
    for line in (work/"others_counts.tsv").read_text().splitlines():
        g,p,*values=line.split()
        other[CODE[p]][int(g),p]=list(map(int,values))
    control=[]
    for aa in sorted(set(CODE.values())-{"*"}):
        data=models["raw"] if aa=="D" else other[aa]
        row,gs=summary(aa,data)
        control.append(row)
    write("other_P",HEADER.replace("DA","XA").replace("DV","XV"),control)

if __name__=="__main__":go(Path(sys.argv[1]))
