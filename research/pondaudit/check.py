"""Offline checks of position counts and cross-references."""
import csv
from tail import HERE, table, rows

with (HERE / "tail.csv").open() as f:
    saved = list(csv.DictReader(f))
assert [list(x.values()) for x in saved] == [list(map(str, x)) for x in table()]
assert len(saved) == 42 and sum(r["same_amino_acid"] == "38" for r in saved) == 37
assert "".join(x["aa"] for x in saved) == rows("research/kozak/example.csv")[0]["predicted_A_with_stop"][:-1]
assert [(saved[i]["aa"], saved[i]["changed_codon"]) for i in [32,37,39]] == [("C","2"),("C","28"),("H","7")]
assert saved[39]["alternate_amino_acids"] == "Q Y" and saved[39]["effects_on_B"] == "outside outside"
assert len([x for x in rows("research/natural/variants.csv") if x["A_site"]=="40" and x["filter"]=="PASS" and x["AC"]=="1"])==2
print("Pond comparison checked for the 42 amino acid positions and saved human variants.")
from tail import sequences
assert sum(dna[-3:] == "TGA" for key, (dna, chain) in sequences().items() if key != "hg38") == 38
