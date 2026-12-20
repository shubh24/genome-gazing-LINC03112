"""Compare group means after normalizing each library. No inferential test."""
import csv
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "gse222464"))
from count import analyze

folder = Path(sys.argv[1])
with open("control.csv") as source:
    rows = []
    for row in csv.DictReader(source):
        result = analyze(folder, row["run"])
        assert result["pairs"] == int(row["pairs"])
        assert ("Ctrl" in row["label"]) == (result["condition"] == "control")
        rows.append({**row, **result})

groups = [[r for r in rows if r["condition"] == k] for k in ("control", "mutant")]
assert list(map(len, groups)) == [2, 2]
fields = ("A30 A40 A60 A90 A129 A_join A_downstream distinct middle late "
          "join1 join2 exon2 exon3 exon4 exon5 join2_3 join2_5 join4_5 published_Rnf2_FPKM")
with open("summary.csv", "w", newline="") as output:
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(["feature", "unit", "control_mean", "mutant_mean", "mutant_over_control"])
    for key in fields.split():
        unit = "FPKM" if key.endswith("FPKM") else "per_100M_pairs"
        def rate(row):
            x = float(row[key])
            return x if unit == "FPKM" else x * 1e8 / row["pairs"]
        a, b = (statistics.mean(map(rate, g)) for g in groups)
        writer.writerow([key, unit, round(a, 4), round(b, 4), round(b / a, 4) if a else "NA"])
