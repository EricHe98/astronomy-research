"""Fixed-sky width and motion diagnostics. Coefficients are per inverse-light unit."""

import numpy as np
from tests import solve, split, arrays, test
from shape import direction, broadening, inverse, track, runs


def sensitivity(x, pa, ref):
    t = (x.mjd.values - 57936.375) / 365.25
    a = 2 * np.deg2rad(x.pa.values - pa)
    color = x.color.values - np.median(x.color)
    levels = lambda q: (q[:, None] == np.unique(q)[1:]).astype(float)
    conditions = np.c_[levels(x.cls.to_numpy()), levels(x.gate.to_numpy()), x.fov]
    dim = x.mag.idxmax()
    allx = np.ones(len(x), bool)
    for tag, include, A in [
        ("fov1", x.fov == 0, None),
        ("fov2", x.fov == 1, None),
        ("early half", x.mjd < x.mjd.median(), None),
        ("late half", x.mjd >= x.mjd.median(), None),
        ("no deepest", runs(x) != runs(x)[np.argmax(x.mag.values)], None),
        ("no extreme 10%", x.mag < x.mag.quantile(0.9), None),
        ("unflagged", (x.multi == 0) & (x.blend == 0), None),
        ("color", allx, np.c_[color, color * np.cos(a), color * np.sin(a)]),
        ("time", allx, np.c_[t, t * np.cos(a), t * np.sin(a)]),
        ("instrument", allx, conditions),
        ("static fourth", allx, np.c_[np.cos(2 * a), np.sin(2 * a)]),
        ("gates + color", allx, np.c_[conditions, color]),
        *[(f"window {j}", x.cls == j, None) for j in np.unique(x.cls)],
    ]:
        if np.sum(include) < 10:
            continue
        try:
            yield tag, solve(x[include], pa, ref, A)
        except ValueError:
            continue


def skyfit(x, ref, acc=True, chrom=True, field=False, trial=0):
    # The position from an LSF fit need not respond like a center of light.
    a = np.deg2rad(x.pa.values)
    u = inverse(x, ref)
    sky = np.c_[np.cos(a), np.sin(a)]
    t = (x.mjd.values - 57936.375) / 365.25
    A = np.c_[sky, t[:, None] * sky, x.plx]
    if acc:
        A = np.c_[A, t[:, None] ** 2 * sky]
    if chrom:
        d = 1.76 - 1.61 / np.pi * np.arctan(0.531 * x.color.values) - x.nu.values
        A = np.c_[A, x.cf.values * d]
    if field:
        A = np.c_[A, x.fov, np.cos(2 * a), np.sin(2 * a)]
    y = x.al.to_numpy()
    w = 1 / np.hypot(0.2, x.err.to_numpy())
    A = A * w[:, None]
    Z = sky * (w * u)[:, None]
    y = y * w
    X = np.c_[A, Z]

    def resid(B):
        return y - B @ (np.linalg.pinv(B) @ y)

    null = resid(A)
    eps = resid(X)
    raw = np.linalg.lstsq(X, y, rcond=None)[0][-2:]
    g = runs(x)
    nkeep = g[-1] + 1
    parts = []
    for j in range(nkeep):
        k = g != j
        parts.append(np.linalg.lstsq(X[k], y[k], rcond=None)[0][-2:])
    parts = np.array(parts)
    dd = np.linalg.norm(raw)
    phi = direction(raw)
    dj = np.linalg.norm(parts, axis=1)
    pj = (np.array([direction(r) for r in parts]) - phi + 180) % 360 - 180
    gain = null @ null - eps @ eps
    summary = dict(
        n=len(x),
        groups=nkeep,
        angle=phi,
        ang_se=pj.std() * np.sqrt(nkeep - 1),
        mas=dd,
        se=dj.std() * np.sqrt(nkeep - 1),
        fitted=gain / (null @ null),
        rms0=np.sqrt(np.mean((null / w) ** 2)),
        rms1=np.sqrt(np.mean((eps / w) ** 2)),
    )
    if trial:
        z0 = Z - A @ (np.linalg.pinv(A) @ Z)
        Q = np.linalg.qr(z0, mode="reduced")[0]
        per = np.array([np.bincount(g, q * null) for q in Q.T])
        sim = per @ (
            2
            * np.random.default_rng(405).integers(2, size=(nkeep, trial), dtype=np.int8)
            - 1
        )
        summary["hits"] = np.count_nonzero((sim * sim).sum(axis=0) >= gain - 1e-9)
    return summary


def report(x, pa):
    ref, tr, res, fit = test(x, pa, 32768)
    print(
        "brightness reference, limits",
        ref,
        x.mag.min(),
        x.mag.max(),
        "multi/blended",
        x.multi.sum(),
        x.blend.sum(),
    )
    print("static", broadening(x))
    for k, v in zip(["train", "reserve", "all"], [tr, res, fit]):
        print(k, {a: round(float(b), 6) for a, b in v.items()})
    for k, v in sensitivity(x, pa, ref):
        print(
            k,
            v["N"],
            round(v["b"] * 100, 3),
            round(v["se"] * 100, 3),
            round(v["axis"], 1),
        )
    for k, q in [
        ("all", x),
        ("train", x[split(x)]),
        ("reserve", x[~split(x)]),
        ("unflagged", x[(x.multi == 0) & (x.blend == 0)]),
    ]:
        q = q.dropna(subset=["al", "cf", "nu", "plx", "err"])
        if len(q) > 12:
            print(
                k,
                "position",
                {a: round(float(b), 4) for a, b in skyfit(q, ref, trial=8192).items()},
            )
    return fit
