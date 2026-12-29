"""Whole-window recovery tests. No validation-sector fluxes used."""

import json

import numpy as np
from scipy.optimize import least_squares

from transits import CENTERS, DUR, SECTORS, fit, light, original

# Table 1 used for evaluation only.
TABLE = np.array(
    [
        [1391.2516, 0.0073, 8.5584, 0.4226],
        [1483.9048, 0.0029, 5.9564, 0.2135],
        [1579.0423, 0.0052, 11.5838, 0.4883],
        [2049.9515, 0.0034, 7.1834, 0.3704],
        [np.nan] * 4,
        [2238.2258, 0.0034, 9.5885, 0.2923],
        [2331.0148, 0.0024, 5.8707, 0.1752],
        [2989.6356, 0.0047, 7.6709, 0.4334],
        [3085.4243, 0.0044, 10.2463, 0.3505],
        [3178.2853, 0.0077, 6.2203, 0.6371],
    ]
)


def hit(r, i):
    return bool(
        r
        and r["good"]
        and r["score"] >= 7
        and 1.5 < r["depth"] < 4.5
        and 0.75 < r["h"] / DUR[i] < 1.25
    )


def concise(r, i):
    if r is None:
        return None
    return {
        **{
            k: round(float(r[k]), 7 if k == "mid" else 4)
            for k in ("mid", "err", "h", "dh", "depth", "dd", "score", "rms")
        },
        "contacts": r["contacts"],
        "n": r["n"],
        "flag": r["flag"],
        "hit": hit(r, i),
    }


def series(i):
    a = original(i)
    variants = {
        "sap": fit(a, i),
        "linear": fit(a, i, degree=1),
        "symmetric": fit(a, i, asym=False),
        "sky": fit(a, i, sky=True),
        "short": fit(a, i, span=0.65),
        "pdc": fit(original(i, "pdc"), i),
        "strict": fit(original(i, "strict"), i),
    }
    return {name: concise(r, i) for name, r in variants.items()}


def eclipse(a):
    # Broad eclipse mask is independent of planet fitting. Approximate local
    # stellar minima by fitting an even profile with free constant baseline.
    t, f, _e, _, _ = a
    out = []
    for name, dt, width, depth in [("A", 0, 0.116, 0.065), ("B", 6.626, 0.152, 0.004)]:
        for n in np.unique(np.rint((t - 1482.90737 - dt) / 14.60857)):
            t0 = 1482.90737 + dt + n * 14.60857
            k = abs(t - t0) < 0.4
            if k.sum() < 350:
                continue
            x = t[k] - t0
            if min(np.sum(abs(x + u * width * 0.78) < 0.03) for u in (-1, 1)) < 30:
                continue
            y = f[k] / np.median(f[k]) - 1

            def res(p, x=x, y=y, width=width):
                loc, h, b, d, l, q = p
                s = np.clip((h - abs(x - loc)) / b, 0, 1)
                return (y + d * s * (1 - q * ((x - loc) / width) ** 2) - l) / 0.002

            r = least_squares(
                res,
                [0, width, 0.04, depth, 0, 0.2],
                loss="soft_l1",
                bounds=(
                    [-0.04, width * 0.86, 0.015, 0, -0.01, -0.2],
                    [0.04, width * 1.14, 0.09, 0.09, 0.01, 0.8],
                ),
            )
            out.append(
                [
                    name,
                    round(float(t0), 6),
                    round(float(r.x[0]) * 1440, 3),
                    round(float(r.x[3]) * 1000, 3),
                ]
            )
    return out


def test():
    from obtain import C, field

    result = {}
    for i, s in enumerate(SECTORS[:10]):
        rng = np.random.default_rng(14100 + int(s))
        a = original(i)
        comp = series(i)
        controls = {}
        if i:
            for path in field(s):
                r = fit(light(path), i)
                controls[path.stem] = concise(r, i)
        windows = []
        # Non-overlapping within each sector, no expected planet in the fit interval.
        for c in np.arange(a[0, 0] + 0.80, a[0, -1] - 0.78, 1.60):
            if abs(c - CENTERS[i]) < 1.1:
                continue
            null = fit(a, i, center=c)
            if null is None:
                continue
            dt = rng.uniform(-0.15, 0.15)
            h = DUR[i] * rng.uniform(0.93, 1.07)
            depth = rng.uniform(2.4, 3.4)
            b = rng.uniform(-0.08, 0.08)
            inj = fit(a, i, center=c, inj=(dt, h, depth, b))
            windows.append(
                {
                    "center": round(float(c), 7),
                    "dt": round(float(dt), 7),
                    "duration": round(float(h), 4),
                    "depth": round(float(depth), 4),
                    "db": round(float(b), 4),
                    "null": concise(null, i),
                    "recovery": concise(inj, i),
                }
            )
        result[str(s)] = {
            "trials": windows,
            "field": controls,
            "fits": comp,
            "eclipses": eclipse(a) if i else [],
        }
        print(
            s,
            len(windows),
            sum(w["recovery"]["hit"] for w in windows),
            comp["sap"]["hit"],
            flush=True,
        )
    (C / "calibration.json").write_text(json.dumps(result, allow_nan=False, indent=1))


def summary(record):
    a = []
    scores = []
    fields = []
    eclipses = []
    for s, row in record.items():
        eclipses += row["eclipses"]
        fields.extend(r for r in row["field"].values() if r)
        for w in row["trials"]:
            scores.append(w["null"])
            r = w["recovery"]
            dt = 1440 * (r["mid"] - w["center"] - w["dt"])
            a.append([int(s), r["hit"], dt, r["err"], r["h"] - w["duration"], r["dh"]])
    a = np.array(a)
    for k in [a[:, 0] == 3, a[:, 0] != 3, np.isin(a[:, 0], [30, 62, 68]), a[:, 0] > 0]:
        b = a[k & (a[:, 1] > 0)]
        print("selected", len(b), k.sum(), "beyond 1 hour", sum(abs(b[:, 2]) > 60))
        if len(b):
            for j in (2, 4):
                print(
                    "bias / rms / normalized rms / p68",
                    np.around(
                        [
                            np.median(b[:, j]),
                            np.mean(b[:, j] ** 2) ** 0.5,
                            np.mean((b[:, j] / b[:, j + 1]) ** 2) ** 0.5,
                            np.quantile(abs(b[:, j]), 0.68),
                        ],
                        3,
                    ),
                )
    for r in (scores, fields):
        print(
            "null",
            sum(t["hit"] for t in r),
            len(r),
            max(t["score"] for t in r),
            sum(t["score"] >= 7 for t in r),
        )
    for star in ("A", "B"):
        z = [r[2] for r in eclipses if r[0] == star]
        print(star, len(z), np.percentile(z, [0, 16, 50, 84, 100]))


if __name__ == "__main__":
    from obtain import C

    test()
    summary(json.loads((C / "calibration.json").read_text()))
