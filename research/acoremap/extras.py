"""Data for the E117 assembly sensitivity and rodent comparisons."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import sys
from compare import get_records, scores, mean, CORE, TESTED, Row, fmt, face
from source import HUMAN, REF, PROTEIN, HERE, ROOT, PANEL, E098, CODE, read, write, changes, peptide, restore, sha


def supplementary(out=HERE):
    other, rows, all_rows, panels, nom = get_records()
    coverage = read(PANEL/"coverage.csv")
    by = {r.species:r for r in rows}
    lookup = {r.species:r for r in other}
    known = {r["assembly"]:r["species"] for r in coverage if r["panel"]=="multiz100"}
    names = {"rn7":"Rattus_norvegicus","OZ077248.1":"Mus_musculus",
             "galGal6":"Gallus_gallus","danRer11":"Danio_rerio",
             "mouse":"Mus_musculus","canis_lupus_familiaris":"Canis_lupus",
             "hg38":HUMAN, **known}
    for t in ("bos_taurus","equus_caballus","felis_catus","ovis_aries"):
        names[t]=t.capitalize()
    reporting=[]
    def register(e,sp,tag,p):
        assert len(p)==42 and "*" not in p
        if sp==HUMAN:
            assert p==PROTEIN
            return
        k = lookup.get(sp)
        reasons = sorted({r["reason"] for r in coverage if r["species"]==sp})
        reporting.append([e,sp,tag,int(sp in by), k.tag if k else "",
                          int(p==k.amino) if k else "", 42-sum(a!=b for a,b in zip(p,PROTEIN)),
                          changes(PROTEIN,p),
                          " ".join(f"{PROTEIN[j]}{j+1}{p[j]}" for j in CORE if PROTEIN[j]!=p[j]),
                          " ".join(reasons)])
    direct={}
    for r in read(HERE.parent/"animalstarts/sequences.csv"):
        tag=r["assembly"]
        p=r["prediction"][:-1]
        register("E067",names[tag],tag+"/"+r["chr"],p)
        if tag in ("rn7","OZ077248.1"):
            sp=names[tag]
            assert sp not in lookup
            direct[sp]=Row(sp,tag,"glires","",p,"E067")
    v = {(r["accession"],r["chrom"],r["start1"]):r["A129"] for r in read(HERE.parent/"kozak_apes/sites.csv")}
    for mode in ("primary","alternates"):
        for r in read(HERE.parent/("kozak_apes/"+mode+".csv")):
            dna=v[r["accession"],r["chrom"],r["start1"]]
            assert sha(dna.encode())==r["A_sha256"]
            sp="_".join(r["species"].split()[:2])
            register("E074",sp,r["accession"]+"/"+r["chrom"],peptide(dna))
    for r in read(HERE.parent/"kozak_outgroups/sites.csv"):
        sp=names[r["source"]]
        register("E075",sp,r["assembly"],r["A_peptide"])
        if sp in direct: assert direct[sp].amino==r["A_peptide"]
    for tag,(dna,p) in E098.items():
        register("E098",names.get(tag,tag),tag,p)
    for r in read(HERE.parent/"pondfish/fish.csv"):
        register("E099",r["species"].replace(" ","_"),r["accession"],r["prediction"])
    for r in read(HERE.parent/"adeep/sites.csv"):
        register("E105",r["assembly"],r["accession"],r["predicted"][-42:])
    write(out,"other_records","source species_or_tag reference in_primary chosen_E073 same_peptide_as_E073 same_as_human_42 changes_from_human core_changes E073_reasons",reporting)
    sectors=[]
    def width(positions):
        a=sorted(((i-11)*100)%360 for i in positions)
        return 360-max(j-i for i,j in zip(a,a[1:]+[a[0]+360]))
    for label,data in [("primary",rows),("without_hare",[r for r in rows if r.species!="Lepus_americanus"])]:
        coords=[i for i in range(11,30) if any(r.amino[i-1]!=PROTEIN[i-1] for r in data)]
        span=width(coords)
        comparisons=[width(c) for c in combinations(range(11,30),len(coords))]
        sectors.append([label," ".join(map(str,coords)),span,len(comparisons),sum(k<=span for k in comparisons),sum(k<=180 for k in comparisons)])
    write(out,"sectors","set positions width_deg combinations at_most_same at_most_180",sectors)
    extra=rows+list(direct.values())
    assert len({r.species for r in extra})==len(extra)==325
    combined=[]
    for label,data in [("aligned",rows),("plus_mouse_and_rat",extra)]:
        w=scores(data,"genus")
        combined.append([label,len(data),len({r.genus for r in data}),sum(r.amino==PROTEIN for r in data),
                         sum(r.amino[18:37]==PROTEIN[18:37] for r in data),
                         fmt(mean(w[i] for i in CORE)),fmt(mean(w[i] for i in TESTED if i not in CORE)),
                         " ".join(sorted(r.species for r in data if r.amino[18:37]!=PROTEIN[18:37])),
                         *face(label,data)[-3:]])
    write(out,"rodents","set species genera same42 same19_37 core_fraction rest_fraction core_exceptions face_trials face_at_least face_fraction",combined)


def hare_protein(folder, out=HERE):
    summary=[]
    retained=[]
    for kind,filename in (("controls","protein_test.tsv"),("reference","protein.tsv")):
        lines=[s.split("\t") for s in (folder/filename).read_text().splitlines()]
        seen={}
        for row in lines:
            if row[0]=="S":
                chrom=row[1]
                assert chrom not in seen
                seen[chrom]=[int(x) for x in row[2:]]
            else:
                assert row[0]=="H"
                p=row[-1]
                assert int(row[5])==sum(a==b for a,b in zip(p,PROTEIN))
                retained.append([kind,*row[1:-1],changes(PROTEIN,p)])
        for k,vals in seen.items():
            summary.append([kind,k,*vals])
    write(out,"hare_scaffolds","set accession bases continuous42 start_stop best_match",summary)
    write(out,"hare_predictions","set accession left1 right1 strand identical_aa start_stop changes",retained)


if __name__=="__main__":
    folder = Path(sys.argv[1])
    supplementary()
    hare_protein(folder)
