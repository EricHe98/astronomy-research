"""Score the 2023 data against the fixed 2022 paths and angular profiles."""

import argparse
from pathlib import Path

import numpy as np

from patterns import (
    BANDS,
    MAIN,
    SHELLS,
    USE,
    data,
    evaluate,
    fine,
    frozen,
    match,
    motion,
    profiles,
    radial,
)


def trial(z1, z2, fore, band="f770w", target=0.82, extra=0, opp=False, wide=False):
    x, m, _s = data(z1, band)
    y, k, _h = data(z2, band)
    j = BANDS.index(band)
    delta = (k[0] - m[0]) / 365.25
    shift = 0.332 * delta
    tr = fore["trace"]

    def extract(z, cube, step):
        b, ok, hp = profiles(z, band, tr, step, opp, target, extra)
        if wide:
            # Broader radial aperture, different edge weighting.
            def window(values):
                return np.mean(
                    [radial(cube[int(opp)], tr, step + d) for d in values], axis=0
                )

            b = window(np.linspace(-0.56, 0.56, 17)) - 0.5 * (
                window(np.linspace(-1.18, -0.87, 5))
                + window(np.linspace(0.87, 1.18, 5))
            )
            ok &= np.isfinite(b)
            hp = fine(b, ok, tr + step, j, target)
        return b, ok, hp

    if target == 0.82 and extra == 0 and not opp and not wide:
        _b1, o1, u = [fore[key][j] for key in ("peak", "valid", "prediction")]
    else:
        _b1, o1, u = extract(z1, x, 0)
    _b2, o2, v = extract(z2, y, shift)
    fraction = (o1 & o2)[:, USE].mean(1)
    retain = MAIN & (fraction >= 0.60)
    sub = match(u[retain], v[retain])
    out = {
        "numbers": SHELLS[retain],
        "coverage": fraction[MAIN],
        "table": sub,
        "keep": retain,
        "left": u,
        "right": v,
        "shift": shift,
        "years": delta,
        "off": match(u[MAIN], v[MAIN]),
        "all_diagonal": np.diag(match(u, v)),
    }
    if retain.sum() >= 5:
        out["scores"] = evaluate(sub)
    if target == 0.82 and extra == 0 and not wide:
        grid, corr = motion(x[int(opp)], y[int(opp)], tr, o1, o2)
        sel = corr[:, retain]
        out.update(
            grid=grid,
            raw=corr,
            corr=sel,
            move=np.array([np.median(a) for a in sel]),
            max_at=grid[np.argmax(sel, axis=0)],
        )
    return out


def show(out, full=True):
    print("kept", out["numbers"], "coverage", out["coverage"].round(2))
    if "scores" in out:
        print(
            "same others difference hits fraction deletion min/max adjacent",
            out["scores"].round(5),
        )
    if full:
        print("diagonal (3 to 16)", out["all_diagonal"].round(3))
        print(out["table"].round(2))
    if "move" in out:
        print(
            "per-shell displacements",
            out["max_at"],
            "median curve maximum, zero and +.35 score",
            out["grid"][out["move"].argmax()],
            out["move"][[8, 15]].round(3),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--freeze", action="store_true")
    args = p.parse_args()
    x = dict(np.load("2022.npz"))
    f = frozen(x)
    file = Path("forecast.npz")
    if args.freeze:
        with file.open("xb") as h:
            np.savez_compressed(h, **f)
    f0 = dict(np.load(file))
    for key in f:
        np.testing.assert_allclose(f[key], f0[key], rtol=0, atol=1e-7)
    print("spacing", np.median(np.diff(f0["trace"][MAIN, 100])))
    for t in f0["prediction"][1:]:
        print(
            "early cross-band",
            evaluate(match(f0["prediction"][0, MAIN], t[MAIN])).round(4),
        )
    if not args.freeze:
        y = dict(np.load("2023.npz"))
        for band in BANDS:
            print(band)
            show(trial(x, y, f0, band))
            print("opposite sector")
            show(trial(x, y, f0, band, opp=True), False)
        for kw in [{"wide": True}, {"target": 1.1}, {"extra": 0.20}]:
            print(kw)
            show(trial(x, y, f0, **kw), False)
