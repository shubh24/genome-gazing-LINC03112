"""Use the same study workbook as the earlier reference analysis."""

import csv
import sys
from pathlib import Path

from model import digest

sys.path.append(str(Path(__file__).resolve().parent.parent / "aneural"))
from screen import sheets


def get_table(book):
    with open("../aneural/sources.csv") as f:
        row = next(r for r in csv.DictReader(f) if r["file"] == "stable2.xlsx")
    assert digest(book) == row["sha256"]
    panels = [{r["P"] for r in rows[1:]} for name, rows in list(sheets(book))[:3]]
    assert list(map(len, panels)) == [1007, 912, 1008]
    return panels
