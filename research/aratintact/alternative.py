"""Explain two close but out-of-tolerance assignments. Post hoc comparison."""

import re
import sys

from assignments import ACETYL, A, Path, books, clean, neutral, write


def analyze(p):
    output = []
    for group, rows in books(p / "Result_files.zip"):
        if group not in ("PH", "LHi"):
            continue
        i, r = min(
            enumerate(rows, 1),
            key=lambda pair: abs(float(pair[1]["Observed Mass Da"]) - neutral(A)),
        )
        pos = re.search(r"\(#(\d+)\)- .*?\(#(\d+)\)", r["Experiment Comment"])
        assert pos and r["Accession Number"] == "P62329"
        s = clean(r["Sequence"])
        m = float(r["Observed Mass Da"])
        trials = 0
        fits = []
        for start in range(len(s)):
            for end in range(start + 1, len(s) + 1):
                for add in [0, ACETYL] if start == 0 else [0]:
                    trials += 1
                    piece = s[start:end]
                    mass = neutral(piece) + add
                    if abs(m / mass - 1) <= 15e-6:
                        fits.append(
                            [
                                piece,
                                int(add > 0),
                                start + 1,
                                end,
                                round(mass, 6),
                                round((m / mass - 1) * 1e6, 5),
                            ]
                        )
        assert len(fits) == 2
        output.extend(
            [
                group,
                i,
                *pos.groups(),
                round(m, 6),
                round(neutral(A), 6),
                round((m / neutral(A) - 1) * 1e6, 5),
                r["Accession Number"],
                s,
                round(neutral(s) + ACETYL, 6),
                r["Number of Matching Fragments"],
                trials,
                *fit,
            ]
            for fit in fits
        )
    write(
        "alternative",
        "group row first last observed_Da rat_A_Da rat_A_ppm assignment whole_sequence whole_Da reported_fragments tested_forms piece acetyl start end piece_Da piece_ppm",
        output,
    )


if __name__ == "__main__":
    analyze(Path(sys.argv[1]))
