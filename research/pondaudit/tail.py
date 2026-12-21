"""Compare the proposed sites with other positions and check saved human variants."""
from pathlib import Path
from itertools import product
import csv
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CODE = dict(zip(map("".join,product("TCAG", repeat=3)),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",strict=True))

def rc(dna):
    return dna.upper().translate(str.maketrans("ACGT","TGCA"))[::-1]

def rows(path):
    with (ROOT/path).open() as f:
        return list(csv.DictReader(f))

def sequences():
    ids=[x["assembly_or_species"] for x in rows("comparisons.csv") if x["source"]=="UCSC" and x["status"]=="intact"]
    blocks=[]
    for block in (ROOT/"blocks.maf").read_text().split("a score=")[1:6]:
        fields=[l.split() for l in block.splitlines() if l.startswith("s ")]
        blocks.append({r[1].split(".")[0]:r[-1] for r in fields})
    result={}
    for assembly in ids:
        dna=rc("".join(b[assembly] for b in blocks).replace("-","")[:129])
        assert len(dna)==129 and CODE[dna[126:]]=="*"
        pep="".join(CODE[dna[k:k+3]] for k in range(0,126,3))
        assert pep[0]=="M" and "*" not in pep
        result[assembly]=(dna,pep)
    assert len(result)==39 and result["hg38"][0]==rc(json.loads((ROOT/"human.json").read_text())["dna"])
    return result

def table():
    seq=sequences()
    human,protein=seq.pop("hg38")
    variants=rows("research/natural/variants.csv")
    for k,aa in enumerate(protein):
        start=k*3
        codon=human[start:start+3]
        alt=[v for v in variants if v["filter"]=="PASS" and int(v["A_site"])==k+1 and v["new_aa"]!=aa]
        assert all(v["codon"]==codon and CODE[v["new_codon"]]==v["new_aa"] for v in alt)
        yield [k+1,aa,codon,len(seq),sum(p[k]==aa for s,p in seq.values()),
               sum(s[start:start+3]!=codon for s,p in seq.values()),
               " ".join(sorted({s[start:start+3] for s,p in seq.values()})),
               " ".join(v["id"] for v in alt)," ".join(v["new_aa"] for v in alt),
               " ".join(v["B_change"] for v in alt)]
if __name__=="__main__":
    with (HERE/"tail.csv").open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow("position aa codon other_references same_amino_acid changed_codon other_triplets saved_PASS_ids alternate_amino_acids effects_on_B".split())
        w.writerows(table())
