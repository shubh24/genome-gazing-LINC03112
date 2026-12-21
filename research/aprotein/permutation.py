"""Best cut score across compatible spectra after shuffling A."""

import json
import random
import sys
from pathlib import Path

from screen import FORMS, fit, getions, output, passes


def maximum(seq, delta, peaks):
    ions = getions(seq, delta)
    top = 0
    ok = False
    for row in peaks:
        n, b, y = fit(ions, row)
        top = max(top, n)
        if passes(n, b, y, len(seq)):
            ok = True
    return top, ok


def scan(rows):
    for name, (s, delta) in list(FORMS.items())[:4]:
        rng = random.Random(723110)
        core = list(s[1:-1])
        p = [r[4] for r in rows if name in dict(r[3])]
        obs, hit = maximum(s, delta, p)
        ret = []
        for _ in range(999):
            rng.shuffle(core)
            ret.append(maximum(s[0] + "".join(core) + s[-1], delta, p))
        yield [
            name,
            len(p),
            obs,
            int(hit),
            len(ret),
            max(z[0] for z in ret),
            sum(z[0] >= obs for z in ret),
            sum(z[1] for z in ret),
        ]


if __name__ == "__main__":
    d = json.loads((Path(sys.argv[1]) / "selected.json").read_text())
    output(
        "permutation",
        "target spectra observed_max any_pass shuffles shuffled_max at_least_observed any_shuffled_pass",
        scan(d),
    )
