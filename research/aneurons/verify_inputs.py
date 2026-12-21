"""Verify expected settings and control sequences against the original inputs."""

import csv
import gzip
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

from aneural_source import get_table
from competition import UNIPROT, records
from convert import members
from fetch import verified
from model import FORMS, digest, write


def verify(root, uniprot):
    with open("../aneural/sources.csv") as f:
        known = {x["file"]: x["sha256"] for x in csv.DictReader(f)}
    for name, sha in known.items():
        assert digest(root / name) == sha
    controls = get_table(root / "stable2.xlsx")
    assert digest(uniprot) == UNIPROT
    with gzip.open(uniprot, "rt") as f:
        human = dict(records(f.read(), True))
    assert len(human) == 42545
    rows = []
    for lab in dict.fromkeys(FORMS.values()):
        if lab.startswith("A_") or lab in ("pTUNAR", "extension_join"):
            continue
        key = lab.split("_")[1]
        seq = human[key]
        fragments = {s.upper() for (s, ac), label in FORMS.items() if label == lab}
        assert all(s in seq for s in fragments)
        rows.append(
            [
                lab,
                len(seq),
                len(fragments),
                int(seq in controls[2]),
                int(seq in controls[0]),
                int(seq in controls[1]),
            ]
        )
    write(
        "positive_controls",
        "target protein_length distinct_queries NGN2 prenatal_cortex adult_cortex",
        rows,
    )
    for group in ("NGN2", "prenatal_cortex", "adult_cortex"):
        parms = ET.parse(root / (group + "_mqpar.xml"))
        api = members(root, group)
        assert all(verified(root / k, v) for k, v in api.items())
        assert parms.findtext("maxPeptideMass") == "4600"
        assert parms.findtext("minPepLen") == "7"
        assert parms.findtext(".//maxMissedCleavages") == "2"
        tags = {field.text for field in parms.iter("string")}
        assert {
            "Carbamidomethyl (C)",
            "Trypsin/P",
            "Acetyl (Protein N-term)",
            "Oxidation (M)",
        } <= tags
        print(group, len(api), "raw files verified")


if __name__ == "__main__":
    verify(Path(sys.argv[1]), Path(sys.argv[2]))
