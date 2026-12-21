"""Draw a sequence diagram from example.csv, in the same direction as the RNA."""

import csv
from pathlib import Path
from xml.sax.saxutils import escape


def chart():
    with open("example.csv") as f:
        human, monkey = csv.DictReader(f)
    assert human["predicted_A_with_stop"] == monkey["predicted_A_with_stop"]
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="920" height="348" viewBox="0 0 920 348" role="img" aria-labelledby="title desc">',
        '<title id="title">One letter can change where B stops</title>',
        '<desc id="desc">Both A readings give cysteine. The same letter is also the first letter of a B triplet. It gives a stop in humans and arginine in the green monkey.</desc>',
        '<rect width="920" height="348" rx="16" fill="#f5f8fb"/>',
    ]
    ink, muted, accent, blue, teal = (
        "#102e44",
        "#435e71",
        "#a83313",
        "#154e89",
        "#08655a",
    )

    def label(x, y, s, size=19, color=ink, bold=400, mono=False, anchor="start"):
        font = "Menlo,Consolas,monospace" if mono else "Arial,Helvetica,sans-serif"
        parts.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="{font}" font-size="{size}" font-weight="{bold}" fill="{color}">{escape(s)}</text>'
        )

    def rect(x, y, w, h, fill, r=8):
        parts.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}"/>'
        )

    label(30, 40, "One letter can change where B stops", 27, ink, 700)
    label(
        30,
        71,
        "Both species have the same 17 DNA letters around each start.",
        19,
        muted,
    )
    label(30, 116, "Species", 17, muted, 700)
    label(228, 116, "DNA letters in A", 17, muted, 700)
    label(469, 116, "A reads 112–114", 17, teal, 700)
    label(682, 116, "B reads 114–116", 17, blue, 700)
    rect(29, 128, 862, 1, "#cbd8e3", 0)
    for j, row in enumerate((human, monkey)):
        y = 172 + 72 * j
        label(30, y + 5, row["species"], 20, ink, 700)
        for i, b in enumerate(row["bases112to116"]):
            x = 240 + i * 39
            if i == 2:
                rect(x - 17, y - 28, 34, 46, "#ffe1d2")
            label(x, y + 5, b, 25, accent if i == 2 else ink, 700, True, "middle")
        rect(456, y - 27, 194, 46, "#e0f2ee")
        rect(669, y - 27, 222, 46, "#e3edfa")
        for i, b in enumerate(row["A38"]):
            label(470 + i * 14, y + 4, b, 21, accent if i == 2 else teal, 700, True)
        for i, b in enumerate(row["B_triplet"]):
            label(683 + i * 14, y + 4, b, 21, accent if i == 0 else blue, 700, True)
        label(526, y + 4, {"C": "cysteine"}[row["A_translation"]], 18, teal)
        label(
            739,
            y + 4,
            {"*": "STOP", "R": "arginine"}[row["B_translation"]],
            18,
            blue,
            700,
        )
    rect(29, 282, 862, 1, "#cbd8e3", 0)
    label(
        30,
        319,
        "Letter 114 is the last letter of one A instruction and the first letter of one B instruction.",
        19,
        muted,
    )
    return "\n".join(parts + ["</svg>", ""])


if __name__ == "__main__":
    Path("overlap.svg").write_text(chart(), encoding="utf-8")
