"""The original cross-arm test and the optical-informed wider search."""

import numpy as np
from jet import GAMMA, C_KMS, survey, LINES, search, sample
from optical import dates
from itertools import permutations


def measured(a, t, wide):
    p, r = survey(a, t)
    if not wide:
        return r["Ha"], [r["Pb"][0], r["Pa"][1]]
    x = sample(a, t, "VIS")
    ha = [search(x, LINES["Ha"], z, 0.050) for z in p]
    for h in ha:
        h[-1] = (
            h[-1] and h[2] >= 0.3 and h[4] >= 0.65 and abs(ha[0][0] - ha[1][0]) > 0.008
        )
    ir = []
    for h, line in zip(ha, ["Pb", "Pa"]):
        z = h[0]
        row = search(sample(a, t, "NIR"), LINES[line], z, 3200 * (1 + z) / C_KMS, 0.075)
        row[-1] = (
            row[-1]
            and row[4] >= 0.65
            and row[1] >= 0.169
            and abs((row[0] - z) / (1 + z)) * C_KMS <= 2600
        )
        ir.append(row)
    return ha, ir


def diff(m):
    return (np.mean([i[0] for i in m]) + 1 - GAMMA) * C_KMS


def table(a, wide):
    grup = {}
    last = -1
    for t in dates(a):
        if t < 58000:
            continue
        if t - last > 2:
            group = t
        last = t
        ha, ir = measured(a, t, wide)
        ok = all(h[-1] for h in ha + ir) and ir[1][0] - ir[0][0] > 0.008
        print(
            t,
            "*" if ok else "-",
            " ".join(f"{i[0]:+.5f}{' ' if i[-1] else 'x'}" for i in ha + ir),
            f"{diff(ha):+.0f} {diff(ir):+.0f}",
        )
        if ok:
            grup.setdefault(group, []).append([diff(ha), diff(ir)])
    if not grup:
        return None
    x, y = np.array([np.mean(v, axis=0) for v in grup.values()]).T
    s = max(600, np.sqrt(np.mean((x - y) ** 2)))
    cost = lambda u: np.sum(((y - u) / s) ** 2)
    test = np.array([cost(v) for v in permutations(x)])
    print(
        "blocks",
        list(grup),
        "opt",
        x.round(),
        "ir",
        y.round(),
        "scale",
        round(s),
        "costs",
        np.round([cost(x), cost(0), cost(y.mean())], 3),
        "rank",
        sum(test <= cost(x) + 1e-9),
        len(test),
    )
    return (
        list(grup),
        x,
        y,
        np.array([cost(x), cost(0), cost(y.mean())]),
        sum(test <= cost(x) + 1e-9),
        len(test),
    )
