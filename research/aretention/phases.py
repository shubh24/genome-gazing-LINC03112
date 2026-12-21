"""Check the solvent phases after seeing two groups of actin assignments."""
import itertools
from collections import Counter
from statistics import median


def phase(t):
    if 0 <= t <= 170:
        return "main"
    if 170 < t < 186:
        return "change"
    if 186 <= t <= 200:
        return "return"
    return "outside"


def repeat_check(repeated, write):
    both = []
    total = 0
    late = []
    direct = 0
    for seq, runs in repeated.items():
        for key, peaks in runs.items():
            total += 1
            counts = Counter(phase(t) for t, *_ in peaks)
            if counts["return"]:
                late.append((seq, key, counts["return"]))
                if counts["main"]:
                    both.append((seq, key, counts["return"]))
            direct += counts["main"]
    def summary(pairs):
        return [
            len({s for s, _, _ in pairs}),
            len({k for _, k, _ in pairs}),
            len(pairs),
            sum(n for _, _, n in pairs),
        ]
    write("repeat_controls", "held_peptides peptide_runs main_scans "
          "return_peptides return_runs return_pairs return_scans "
          "both_peptides both_runs both_pairs return_scans_with_earlier",
          [[len(repeated), total, direct, *summary(late), *summary(both)]])


def check_phases(scans, repeated, t, methods):
    points, support, best_window, centers, write = methods
    repeat_check(repeated, write)
    known = ("actin", "ELLAVPDNYK")
    unknown = "unassigned"
    all_points = list(points(scans))
    rows = []
    for period, group in itertools.product(("main", "change", "return"), (*known, unknown)):
        subset = [p for p in all_points if phase(p.s.rt) == period and p.s.group == group]
        measured = [p.s.rt for p in subset]
        shift = [abs(p.s.rt - p.s.aligned) for p in subset]
        rows.append([period, group, *support(subset),
                     min(measured, default=None), median(measured) if measured else None,
                     max(measured, default=None), max(shift, default=None),
                     sum(x > 5 for x in shift)])
    write("phases", "phase group scans runs brains min_min median_min max_min max_shift_min shifts_gt_5", rows)

    late = [p for p in all_points if phase(p.s.rt) == "return"]
    actin = [p for p in late if p.s.group == "actin"]
    empty = [p for p in late if p.s.group == unknown]
    within_run = [p for p in empty if any(q.s.key == p.s.key for q in actin)]
    outside_brain = [
        p for p in empty
        if any(q.s.brain != p.s.brain and abs(p.s.rt - q.s.rt) <= t for q in actin)
    ]
    best = best_window([p for p in all_points if p.s.group == unknown and p.separate(t)], t)
    lo = min(p.s.aligned for p in best)
    hi = max(p.s.aligned for p in best)
    hits = [q for q in actin if lo <= q.s.aligned <= hi]
    write("late", "T_min scans_same_run runs_same_run brains_same_run "
          "scans_near_other_brain runs_near_other_brain brains_near_other_brain "
          "actin_in_primary_window window_runs window_brains",
          [[t, *support(within_run), *support(outside_brain), *support(hits)]])

    refs = [s for s in scans if phase(s.rt) == "main"]
    main = list(points(refs))
    call = [p for p in main if p.s.group == unknown]
    groups = []
    windows = []
    for value in [0.25, t, 1.0, 2.0]:
        for group in (*known, unknown):
            here = [p for p in main if p.s.group == group]
            times = centers(refs, group)
            apart = [p for p in here if p.separate(value)]
            groups.append([value, group, *support(here),
                           median(times) if group in known else None,
                           sum(p.aligned_a <= value for p in here),
                           sum(p.aligned_e <= value for p in here),
                           sum(p.nearest <= value for p in here), *support(apart)])
        # Keep every non-overlapping group. Choose the most brains first.
        remaining = [p for p in call if p.separate(value)]
        while remaining:
            top = best_window(remaining, value)
            times = [p.s.aligned for p in top]
            vals = [p.s.ppm for p in top]
            windows.append([value, top[0].s.z, *support(top), min(times), max(times),
                            min(vals), max(vals), " ".join(str(p.s.index) for p in top)])
            remaining = [p for p in remaining if p not in top]
    write("main", "T_min group scans runs brains aligned_center_min aligned_actin "
          "aligned_other nearby_local separate separate_runs separate_brains", groups)
    write("main_windows", "T_min charge scans runs brains low_min high_min low_ppm high_ppm indices", windows)
