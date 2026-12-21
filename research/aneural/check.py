"""Offline verification for the Duffy protein search comparison."""
import csv
from pathlib import Path
from screen import A, PARTS, anchor, compare, il, TUNAR

def rows(name):
    with open(Path(name+".csv")) as f:
        return list(csv.DictReader(f))

assert len(A)==42 and anchor(A)==634 and len(TUNAR)==48
fragments=[line.split()[1] for line in Path("../peptide/findings.txt").read_text().splitlines() if line.startswith("A ")]
assert tuple(fragments)==PARTS
assert compare("control",[A])[3:9]==[1]*6
assert compare("test",[il(A)])[3:9]==[0,1,1,1,1,1]
assert compare("negative",["Y"*42])[3:9]==[0]*6
m=rows("matches")
assert [int(r["n"]) for r in m]==[1007,912,1008,3331,98410,53326,84450]
assert all(r[k]=="0" for r in m for k in ("exact_A","A_IL","first_IL","middle_IL","last_IL"))
assert [int(r["any7_IL"]) for r in m]==[0,0,0,1,28,19,21]
assert [int(r["TUNAR_IL"]) for r in m]==[0]*6+[1]
for i,r in enumerate(rows("searches")):
    assert r["reference_ORFs"]==m[i+4]["n"]
    assert r["table_rows"]==r["exact_id_sequence_matches"]==m[i]["n"]
    assert r["min_peptide_length"]=="7" and r["max_peptide_mass_Da"]=="4600"
l=rows("loci")
assert len(l)==4 and all(r["A_overlap"]=="0" for r in l)
assert [int(r["short32_52"]) for r in l]==[13,6,32,10]
ctrl=rows('controls')
assert len(ctrl)==12
assert [int(r["distinct_32_52_residues"]) for r in ctrl[1::4]]==[103,34,100]
for i,r in enumerate(ctrl[::4]):
    assert r["in_table"]==l[i]["short32_52"]
    assert int(r["max_KDsum_in_table"])<380<=int(r["max_KDsum_database"])<634
    assert ctrl[4*i+1]["in_table"]==ctrl[4*i+2]["distinct_32_52_residues"]=="0"
s=rows("short_match")
assert len(s)==1 and s[0]['chrom']=='chr11'
assert il(s[0]["A_word"])==il(s[0]["protein_word"])==il(A[11:18])
assert rows("TUNAR")[0]["extra_before"]=="60"
assert len(rows("sources"))==7
print("Duffy reference and assignment comparisons verified")
