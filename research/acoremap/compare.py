"""E117. Compare conservation by site, interval, species group and helix angle."""
from __future__ import annotations

import math
import random
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from statistics import mean

from source import (E098, HERE, HUMAN, PANEL, PROTEIN, REF, TREES, changes, leaves,
                    nominated, peptide, prune, read, readtree, restore, sha, write)

N = 25000
SITE = range(42)
TESTED = range(1, 42)
CORE = range(18, 37)
HELIX = (11, 29)
SEED = 1172026


@dataclass(frozen=True)
class Row:
    species: str
    tag: str
    group: str
    dna: str
    amino: str
    panel: str
    gap: int = 0

    @property
    def genus(self):
        return self.species.split("_")[0]


def old_panel():
    mammal_tags = {r["assembly"] for r in read(PANEL/"coverage.csv") if r["panel"]=="multiz100"}
    nonmammals = [Row(tag,tag,"E098",d,p,"multiz100") for tag,(d,p) in E098.items() if tag not in mammal_tags]
    for r in read(HERE.parent / "pondfish/fish.csv"):
        dna = r["DNA"]
        p = peptide(dna)
        assert p == r["prediction"]
        tag = r["accession"]
        nonmammals.append(Row(tag,tag,"E099",dna,p,"E099"))
    assert len(nonmammals) == 26
    return nonmammals


def get_records():
    original = {(r["panel"],r["assembly"]):r for r in read(PANEL/"assemblies.csv")}
    selected = {(r["panel"],r["assembly"]) for r in read(PANEL/"species.csv")}
    nom = nominated(read(PANEL/"coverage.csv"))
    raw = read(HERE / "records.csv")
    assert len(raw)==len(original)==395
    keep, panels, all_rows = [], defaultdict(list), defaultdict(list)
    visited = set()
    for r in raw:
        k = (r["panel"],r["tag"])
        v = original.pop(k)
        dna = restore(r["triplet_changes"])
        p = peptide(dna)
        assert v["species"] == r["species"] and sha(dna.encode()) == v["A_sha256"]
        assert changes(PROTEIN,p) == r["aa_changes"]
        assert int(r["E098_or_human"]) == (v["species"] in nom)
        a = Row(r["species"],r["tag"],r["group"],dna,p,r["panel"],int(r["gap_cols"]))
        assert int(r["chosen"]) == (k in selected)
        if k in selected:
            keep.append(a)
        seen_key = (a.panel,a.species)
        assert int(r["panel_first"]) == (seen_key not in visited)
        if seen_key not in visited:
            panels[a.panel].append(a)
        visited.add(seen_key)
        all_rows[a.species].append(a)
    assert len(keep) == len(selected) == len({r.species for r in keep}) == 334
    all_nonhuman = [r for r in keep if r.species != HUMAN]
    primary = [r for r in keep if r.species not in nom]
    assert len(primary)==323
    return all_nonhuman, primary, all_rows, panels, nom


def weights(rows,mode):
    def key(r):
        return {"genus":r.genus,"species":r.species,"group":r.group,"dna":r.dna}[mode]
    counts = Counter(key(r) for r in rows)
    # Scale each class to one unit. Repeated sequences or closely sampled genera
    # therefore cannot dominate the results unless species weighting is requested.
    return [Fraction(1, len(counts)*counts[key(r)]) for r in rows]


def scores(rows,mode):
    w = weights(rows,mode)
    assert sum(w)==1
    return [sum((v for r,v in zip(rows,w) if r.amino[i]!=PROTEIN[i]),Fraction(0)) for i in SITE]


def fmt(v):
    return round(float(v),9)


def describe(name,rows,mode):
    mismatch = scores(rows,mode)
    win = {i:sum(mismatch[i:i+19])/19 for i in range(1,24)}
    low = min(win.values())
    core = win[18]
    other = mean(mismatch[i] for i in TESTED if i not in CORE)
    out = [name,mode,len(rows),len({r.genus for r in rows}) if name!="old_nonmammals" else "",
           len({r.dna for r in rows}),len({r.amino for r in rows}),
           sum(r.amino==PROTEIN for r in rows), sum(r.amino[18:37]==PROTEIN[18:37] for r in rows),
           sum(v!=0 for v in mismatch),sum(mismatch[i]!=0 for i in CORE),fmt(core),fmt(other),
           sum(mismatch[i]!=0 for i in range(10,29)),
           sum(v<core for v in win.values()),sum(v==core for v in win.values()),fmt(low),
           " ".join(str(i+1) for i,v in win.items() if v==low)]
    return out


def details(rows):
    wg = scores(rows,"genus")
    for i in SITE:
        word = REF[3*i:3*i+3]
        j = 3*i
        changes_at = [r for r in rows if r.amino[i]!=PROTEIN[i]]
        synonyms = [r for r in rows if r.dna[j:j+3]!=word and r.amino[i]==PROTEIN[i]]
        alt = Counter(r.amino[i] for r in changes_at)
        yield [i+1, PROTEIN[i], word, len(rows), len(changes_at), len({r.genus for r in changes_at}),
               len({r.group for r in changes_at}),fmt(wg[i]),len(synonyms),len({r.genus for r in synonyms}),
               " ".join(f"{a}={n}" for a,n in sorted(alt.items())),
               " ".join(sorted({r.dna[j:j+3] for r in synonyms})),
               " ".join(sorted(r.species for r in changes_at))]


def intervals(rows):
    m = scores(rows,"genus")
    for i in range(1,24):
        stop = i+19
        exact = sum(r.amino[i:stop]==PROTEIN[i:stop] for r in rows)
        num = sum(r.amino[j]!=PROTEIN[j] for r in rows for j in range(i,stop))
        yield [i+1,stop,exact,len(rows),num,sum(v!=0 for v in m[i:stop]),
               fmt(mean(m[i:stop])),fmt(mean(v for j,v in enumerate(m) if j and not i<=j<stop))]


def null_windows(values):
    rng = random.Random(SEED)
    # Integer scores preserve exact ties.
    lcm=math.lcm(*(v.denominator for v in values))
    x = [int(v*lcm) for v in values]
    assert len(x)==41
    target = sum(x[17:36])
    first = best = 0
    for _ in range(N):
        rng.shuffle(x)
        win = sum(x[:19])
        first += win<=target
        low = win
        for j in range(19,41):
            win += x[j]-x[j-19]
            low = min(low,win)
        best += low<=target
    return [first,best]


def harmonic(vals,deg):
    # Centered first harmonic. Angles begin at zero on the first site.
    m = float(mean(vals))
    x = [m-float(v) for v in vals]
    a = [math.radians(i*deg) for i in range(len(x))]
    cs = [math.cos(t) for t in a]
    sn = [math.sin(t) for t in a]
    def mag():
        return math.hypot(sum(t*c for t,c in zip(x,cs)),sum(t*s for t,s in zip(x,sn)))
    total = sum(abs(t) for t in x)
    if total<1e-14:
        return 0.0,0,0,""
    obs = mag()
    rng = random.Random(SEED+len(vals)+deg)
    beats=0
    for _ in range(N):
        rng.shuffle(x)
        beats += mag() >= obs-1e-12
    return fmt(obs/total),N,beats,fmt((1+beats)/(1+N))


def face(name, rows, mode="genus", start=11, end=29, deg=100, x=None):
    if x is None:
        vals = scores(rows,mode)[start-1:end]
        diffs = [r for r in rows if r.amino[start-1:end]!=PROTEIN[start-1:end]]
        ng = len({r.genus for r in diffs})
        nv = sum(v!=0 for v in vals)
        status = "enough_for_screen" if nv>=4 and ng>=4 else "sparse"
    else:
        vals = x
        nv = len({v for v in vals})
        ng = ""
        status = "control"
    return [name,mode,start,end,deg,nv,ng,status,*harmonic(vals,deg)]


def min_changes(tree, aa):
    # Unit replacement cost. Skip branch lengths. This handles multifurcations.
    states = sorted(set(aa.values()))
    if len(states)==1:
        return 0
    def solve(t):
        if isinstance(t,str):
            return [0 if s==aa[t] else 10000 for s in states]
        costs = [0]*len(states)
        for child in t:
            sub = solve(child)
            replace = 1+min(sub)
            for j,c in enumerate(sub):
                costs[j] += min(c,replace)
        return costs
    return min(solve(tree))


def tree_summary(panels, nom):
    for k in TREES:
        tree = readtree((HERE / (k+".nwk")).read_text())
        assert set(leaves(tree)) == {r.tag for r in panels[k]}
        for scope in ("new_plus_human","with_old"):
            data = {r.tag:r for r in panels[k] if scope=="with_old" or r.species not in nom or r.species==HUMAN}
            sub = prune(tree, set(data))
            assert sum(r.species == HUMAN for r in data.values()) == 1
            for i in SITE:
                v = {tag:r.amino[i] for tag,r in data.items()}
                steps = min_changes(sub,v)
                assert steps>=len(set(v.values()))-1
                yield [k,scope,len(data),i+1,PROTEIN[i],sum(a!=PROTEIN[i] for a in v.values()),steps]


def run(out=HERE):
    all_nonhuman, rows, all_rows, panels, nom = get_records()
    old_non = old_panel()
    audits = []
    for name, group in sorted(all_rows.items()):
        if len(group) > 1:
            audits.append([name,len(group),len({r.dna for r in group}),len({r.amino for r in group}),
                           " ".join(f"{r.panel}/{r.tag}" for r in group)])
    write(out,"duplicates","species assemblies distinct_dna distinct_peptides assemblies_in_panel", audits)
    regions=[]
    for window,idx in [
        ("19-37",list(CORE)),("2-18",list(range(1,18))),
        ("38-42",list(range(37,42))),("2-18_and_38-42",[i for i in TESTED if i not in CORE]),
        ("11-29",list(range(10,29))),("19-29",list(range(18,29))),("2-42",list(TESTED))]:
        exact_dna=exact_aa=unchanged=changed=0
        for r in rows:
            same=all(r.amino[i]==PROTEIN[i] for i in idx)
            dna_same=all(r.dna[i*3:i*3+3]==REF[i*3:i*3+3] for i in idx)
            exact_dna+=dna_same
            exact_aa+=same
            for i in idx:
                if r.dna[i*3:i*3+3]!=REF[i*3:i*3+3]:
                    if r.amino[i]==PROTEIN[i]: unchanged+=1
                    else: changed+=1
        regions.append([window,len(idx),len(rows),exact_dna,exact_aa-exact_dna,len(rows)-exact_aa,
                        unchanged,changed,fmt(mean(scores(rows,"genus")[i] for i in idx))])
    write(out,"regions","positions sites species same_DNA diff_DNA_same_aa diff_aa synonymous_codons changed_aa_codons genus_mismatch_fraction",regions)
    exclusions=Counter((r["panel"],r["reason"]) for r in read(PANEL/"coverage.csv"))
    write(out,"exclusions","panel reason assembly_rows",([a,b,n] for (a,b),n in sorted(exclusions.items())))
    write(out,"sites","position human codon species changed changed_genera changed_groups genus_mismatch_fraction synonymous synonymous_genera amino_counts other_synonymous_codons changed_species", details(rows))
    write(out,"windows","start end exact species mismatches variable_sites genus_mismatch_fraction rest_fraction", intervals(rows))
    nop = [r for r in rows if r.group!="primates"]
    strict = [r for r in rows if not r.gap and len({a.amino for a in all_rows[r.species]})==1]
    nohare = [r for r in rows if r.species!="Lepus_americanus"]
    sets = [("primary",rows,mode) for mode in ("genus","species","dna","group")]
    sets += [("strict",strict,"genus"),("nonprimates",nop,"genus"),("without_hare",nohare,"genus"),
             ("all_nonhuman",all_nonhuman,"genus"),("old_nonmammals",old_non,"species")]
    for k in TREES:
        sets.append((k,[r for r in panels[k] if r.species not in nom],"genus"))
    for k in sorted({r.group for r in rows}):
        sets.append(("only_"+k,[r for r in rows if r.group==k],"genus"))
        sets.append(("without_"+k,[r for r in rows if r.group!=k],"genus"))
    write(out,"sets","panel weight species genera dna_types aa_types same42 same19_37 variable_sites variable19_37 core_fraction rest_fraction variable11_29 better_windows tied_windows min_fraction best_starts",
          (describe(*s) for s in sets))
    write(out,"trees","panel sample leaves_with_human position human mismatches min_changes",tree_summary(panels,nom))
    permutations=[]
    for name,data,mode in [sets[0],sets[5],sets[6]]:
        a,b = null_windows(scores(data,mode)[1:])
        permutations.append([name,mode,SEED,N,a,fmt((1+a)/(1+N)),b,fmt((1+b)/(1+N))])
    write(out,"null","panel weight seed trials single_at_most single_fraction any_at_most any_fraction",permutations)
    faces=[face("primary",rows),face("primary",rows,start=19),face("primary",rows,end=33)]
    faces += [face("primary",rows,deg=d) for d in (95,105)]
    faces += [face(*s) for s in (sets[1],sets[3],sets[4],sets[5],sets[6],sets[9],sets[10])]
    faces += [face("constant",[],mode="none",x=[0]*19),
              face("one_side",[],mode="none",x=[int(math.cos(math.radians(100*j))<0) for j in range(19)])]
    write(out,"face","panel weight start end angle variable_sites_or_control_values changed_genera status amplitude trials at_least fraction",faces)
    print("Saved the site, interval, tree and helix comparisons.")


if __name__=="__main__":
    run()
