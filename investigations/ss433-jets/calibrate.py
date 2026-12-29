"""Comparison to Waisberg Fig. 2, blind line recovery and background tests."""

import numpy as np
from jet import survey, forecast, C_KMS, LINES, data, filters, search, arm_of

TRUTH = dict(
    zip(
        [57894, 57901, 57924, 57934, 57949],
        [
            [0.016, 0.062],
            [0.027, 0.041],
            [-0.049, 0.111],
            [-0.072, 0.131],
            [-0.108, 0.183],
        ],
    )
)


def assess(a):
    both = 0
    bias = []
    for t, truth in TRUTH.items():
        _, r = survey(a, t)
        ha = np.array([i[0] for i in r["Ha"]])
        ok = all(i[-1] for i in r["Ha"]) and np.max(abs(ha - truth)) < 0.006
        both += ok
        ir = np.array([r["Pb"][0][0], r["Pa"][1][0]])
        print(t, ha.round(5), ok, ir.round(5))
        if ok and np.max(abs(ir - truth)) < 0.006:
            bias.extend((ir - ha) * C_KMS / (1 + ha))
    assert both >= 3
    print(
        "benchmark pairs",
        both,
        "aligned sides",
        len(bias),
        "IR minus optical",
        np.round(bias),
    )


def fake(x, ok, z, lab, rng):
    # Inject into normalized spectra before matched filtering, without correcting for displaced contaminant lines.
    v = C_KMS * np.log(x / (lab * (1 + z)))
    width = rng.uniform(380, 1100)
    amp = rng.choice([0.12, 0.25, 0.55])
    kind = rng.integers(3)
    if kind == 0:
        y = amp / (1 + (v / (1.1 * width)) ** 2)
    elif kind == 1:
        y = amp * np.exp(-0.5 * (v / np.where(v < 0, width, 0.55 * width)) ** 2)
        if rng.random() < 0.5:
            y = amp * np.exp(-0.5 * (v / np.where(v > 0, width, 0.55 * width)) ** 2)
    else:
        y = amp * (
            np.exp(-0.5 * (v / (0.75 * width)) ** 2)
            + rng.uniform(0.4, 0.95)
            * np.exp(
                -0.5
                * ((v - rng.choice([-1, 1]) * rng.uniform(1200, 2500)) / (0.7 * width))
                ** 2
            )
        )
    core = abs(v) < 700
    return y, amp, kind, core.any() and ok[core].mean() >= 0.55


def inject(a, rep=60):
    rng = np.random.default_rng(433)
    counts = []
    for line, j in [("Ha", 0), ("Ha", 1), ("Pb", 0), ("Pa", 1)]:
        linew = LINES[line]
        records = []
        for t in TRUTH:
            arm = arm_of(line, forecast(t)[j])
            x, y, good, base, err = data(a, t, arm)
            sham = x, filters(y, good)
            for i in range(rep):
                z = forecast(t)[j] + rng.uniform(-0.018, 0.018)
                for _ in range(500):
                    lab = linew * rng.uniform(0.885, 1.115)
                    if (
                        x[0] < lab * (1 + z - 0.03)
                        and x[-1] > lab * (1 + z + 0.03)
                        and min(abs(lab * (1 + z) / linew - 1 - np.array(TRUTH[t])))
                        > 0.012
                    ):
                        break
                else:
                    raise ValueError
                model, amp, kind, valid = fake(x, good, z, lab, rng)
                fit = search(
                    (x, filters(y + model, good)),
                    lab,
                    forecast(t)[j],
                    minimum=0.10 if line == "Ha" else 0.075,
                )
                off = search(
                    sham, lab, forecast(t)[j], minimum=0.10 if line == "Ha" else 0.075
                )

                def dv(r):
                    return abs(r[0] - z) * C_KMS / (1 + z) if r[-1] else np.inf

                records.append((amp, kind, valid, dv(fit), dv(off), fit[5], off[5]))
        amp, kind, ok, m, n, u, v = np.array(records).T
        q = ok == 1
        print(
            line,
            j,
            "of",
            len(m),
            "usable",
            q.sum(),
            "within 1200",
            sum(q & (m < 1200)),
            "per line shape",
            [sum(q & (m < 1200) & (kind == k)) for k in range(3)],
            "wrong wavelength",
            sum(q & (n < 1200)),
            "of",
            q.sum(),
            "median/84",
            np.percentile(m[q & (m < 1200)], [50, 84]).round(),
        )
        counts.append([sum(q), sum(q & (m < 1200)), sum(q & (n < 1200))])
    return np.array(counts)


if __name__ == "__main__":
    from pathlib import Path

    a = dict(np.load(Path(__file__).with_name("spectra.npz")))
    assess(a)
    inject(a)
