"""Write initial coefficients using training epochs alone, then score the reserve."""

from pathlib import Path

import numpy as np
import pandas as pd

from motion import fit, model, solve, split
from obtain import GIANT

KINDS = ("base", "free", "locked", "acc", "annual")


def make(d, z):
    rows = []
    for r in d.itertuples():
        if r.KIC in GIANT:
            continue
        x = z[str(r.KIC)]
        if len(x) < 16:
            rows.append([r.KIC, len(x), "missing"])
            continue
        for key in KINDS:
            a = fit(x, r, key)
            m = model(x, r, key, a.ci)
            v, _, chi = solve(m, x[:, 3], np.hypot(x[:, 4], 0.15))
            assert abs(a.chi - chi) < 1e-5
            rows.append([r.KIC, len(x), key, chi, a.inc, a.axis, a.plx, a.ci, *v])
    return pd.DataFrame(
        [line + [np.nan] * (17 - len(line)) for line in rows],
        columns=["KIC", "used", "model", "cost", "incl", "a", "parallax", "cosi"]
        + [f"b{k}" for k in range(9)],
    )


def score(r, x, fore):
    f = fore[fore.KIC == r.KIC]
    tr = split(x)
    assert (f.used == tr.sum()).all()
    g = x[~tr]
    scores = {}
    for row in f.itertuples():
        m = model(g, r, row.model, row.cosi)
        v = np.array([getattr(row, f"b{k}") for k in range(m.shape[1])])
        scores[row.model] = np.sum((g[:, 3] - m @ v) ** 2 / (g[:, 4] ** 2 + 0.15**2))
    return scores


def describe(f):
    for r, k in f.groupby("KIC"):
        t = k.set_index("model")
        if "free" not in t.index:
            print(r, "unavailable")
            continue
        u = t.loc["free"]
        l = t.loc["locked"]
        print(
            r,
            int(u.used),
            np.round(
                [
                    t.loc["base"].cost - u.cost,
                    u.incl,
                    u.a,
                    u.parallax,
                    l.cost - u.cost,
                    l.incl,
                    t.loc["acc"].cost - u.cost,
                    t.loc["annual"].cost - u.cost,
                ],
                3,
            ),
        )


if __name__ == "__main__":
    import argparse

    from obtain import C, roster

    p = argparse.ArgumentParser()
    p.add_argument(
        "--train", action="store_true", help="use the early packet in the cache only"
    )
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if args.train:
        d = roster()
        with np.load(C / "train.npz") as z:
            f = make(d, z)
    else:
        d = pd.read_csv("orbits.csv", dtype={"source_id": str})
        with np.load("sky.npz") as z:
            f = make(d, {k: (v[split(v)] if len(v) else v) for k, v in z.items()})
    if args.write:
        path = Path("forecast.csv")
        if path.exists():
            raise FileExistsError("Keep the original coefficients.")
        f.to_csv(path, index=False, float_format="%.13g", lineterminator="\n")
    describe(f)
