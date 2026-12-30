"""Known two-line binaries, noise and injection controls."""

import numpy as np
from obtain import stars
from orbit import twolines, amps, projected, search, shuffled

REF = {
    5285607: (1.557, 1.346),
    6864859: (1.411, 1.354),
    6778289: (1.512, 1.092),
    4285087: (1.135, 1.101),
    6131659: (0.942, 0.703),
    6781535: (1.003, 1.034),
}


def build():
    from extract import correlation, pixels
    from lines import field

    result = {}
    for k in REF:
        m, b = pixels(k, "cal")
        result[str(k)] = np.c_[m, correlation(b).sum(1)]
    for j in range(1, 10):
        t, u, p = field(j)
        result[f"t{j}"], result[f"u{j}"], result[f"p{j}"] = t, u, p
        print(j, t, flush=True)
    np.savez_compressed("standards", **result)


def run():
    results = np.load("standards.npz")
    s = stars()
    success = []
    for k, mass in REF.items():
        a = results[str(k)]
        u = projected(a[:, 0], s.loc[k])
        fit = twolines(a[:, 5:], u)
        ref = amps(*mass, s.loc[k])
        ok = np.all(abs(fit[1:3] - ref) <= np.maximum(5, 0.08 * ref))
        print(k, ref.round(1), fit[1:3].round(1), ok)
        success.append(ok)
    assert sum(success) >= 4
    rec = []
    for j in range(1, 10):
        t, u, p = [results[f"{key}{j}"] for key in "tup"]
        row = []
        for f in [0, 0.02, 0.04, 0.06]:
            z = np.array([p[0] + f * p[2], p[1]])
            r = search(z, t[3], u)
            null = shuffled(z, t[3], u, n=1999, seed=450 + j)
            row.append([r[0], r[1], sum(null[1:] >= null[0] - 1e-8)])
        print(j, t[2], np.round(row, 1).ravel(), flush=True)
        rec.append(
            [row[0][2] < 20] + [v[2] < 20 and abs(v[0] - t[2]) <= 6 for v in row[1:]]
        )
    print("False alerts, recoveries at 2/4/6 percent", np.sum(rec, axis=0))


if __name__ == "__main__":
    import sys

    if "--build" in sys.argv:
        build()
    run()
