"""E118. Distinguish raw scans from comparisons and repeated controls."""

import sys

from assignments import HERE, read, write


def n(rows, key=None):
    return len({r["scan"] for r in rows if key is None or r[key] == "1"})


def summary(group):
    a = read(HERE / (group + "_summary.csv"))
    b = read(HERE / (group + "_fragments.csv"))
    c = read(HERE / (group + "_survey.csv"))
    out = []
    for name, pattern in [
        ("A", "rat_"),
        ("known", "control_"),
        ("thymosin", "thymosin_"),
    ]:
        sub = [r for r in a if r["form"].startswith(pattern)]
        fragments = [r for r in b if r["form"].startswith(pattern)]
        matches = [r for r in fragments if r["isolated"] == "1"]
        with_survey = [r for r in matches if r["survey_match"] == "1"]
        passed = [r for r in with_survey if r["pass"] == "1"]
        surveys = [r for r in c if r["form"].startswith(pattern)]
        out.append(
            [
                name,
                len(sub),
                sum(int(r["MS1_isotopes"]) > 0 for r in sub),
                sum(int(r["adjacent"]) > 0 for r in sub),
                sum(int(r["MS2_survey_pass"]) > 0 for r in sub),
                sum(int(r["within_range_pass"]) > 0 for r in sub),
                n(surveys),
                n(surveys, "previous"),
                n(fragments, "nominal"),
                n(matches),
                n(matches, "charge_mass_match"),
                n(matches, "pass"),
                n(with_survey),
                n(passed),
                n(passed, "reported_range"),
                n(with_survey, "pass01"),
                max((int(r["cuts"]) for r in matches), default=0),
                max((int(r["cuts"]) for r in with_survey), default=0),
            ]
        )
    write(
        group + "_counts",
        "group forms with_survey with_repeated_survey with_both with_both_in_range surveys repeated_surveys nominal_MS2 MS2 selected_charge_mass pass_fragment MS2_with_survey both both_in_range both01 max_cuts max_cuts_with_survey",
        out,
    )
    print(group, out)


if __name__ == "__main__":
    summary(sys.argv[1])
