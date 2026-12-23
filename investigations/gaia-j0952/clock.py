"""Re-fit winning cycle assignments. Compare pulse shapes and seasonal jackknives."""

import json
import warnings
from functools import lru_cache
from hashlib import sha256

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.special import roots_legendre

from archive import DAY, HERE, P, series, target
from search import phot

grid, weight = roots_legendre(9)
weight /= 2


@lru_cache(maxsize=1)
def start():
    r = pd.read_csv(P / "cycles.csv").iloc[0]
    t = -1200.0 * DAY
    u = (t - r.mid) / r.b
    ph = r.offset + u * (r.n + u * (r.q + u * r.jerk))
    p = r.b / (r.n + u * (2 * r.q + 3 * r.jerk * u))
    t -= (ph - 2 * np.rint(ph / 2)) * p
    return t, p, r.pdot


def eph(v):
    T0, PER, _ = start()
    return (T0 + v[0], PER + v[1] * 1.0e-5, v[2] * 1.0e-12)


def distances(t, epoch, p, dp):
    x = (t - epoch) / p
    ph = x * (1.0 + x * dp * (-0.5 + x * dp * (11.0 / 18.0)))
    k = np.rint(ph)
    return (ph - k) * p / (1.0 - dp * x), k.astype(np.int64)


def measured(a):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t, y, e = phot(a)
    i, j = np.where(np.isfinite(t + y + e))
    q = pd.DataFrame(dict(t=t[i, j], loss=y[i, j], error=e[i, j], visit=i, af=j + 1, dt=4.42))
    return q.sort_values("t").reset_index(drop=True)


def wave(r, w, h, kind):
    # The time scale w is the Gaussian sigma or the half duration.
    u = abs(r / w)
    if kind == "gauss":
        return np.exp(-0.5 * u * u)
    if kind == "cos":
        return 0.5 + 0.5 * np.cos(np.pi * u.clip(0, 1))
    if kind == "flat":
        return np.clip((1 - u) / h, 0, 1)
    if kind == "disc":
        # Equal radii, surface brightness uniform, h = b/(2R).
        def area(x):
            return 2.0 / np.pi * (np.arccos(x) - x * np.sqrt(np.maximum(0, 1 - x * x)))

        return area(np.sqrt(h**2 + (1 - h * h) * np.minimum(1.0, u) ** 2)) / area(h)
    raise ValueError(kind)


def prediction(t, duration, v, kind):
    d, k = distances(t, *eph(v))
    amp = np.where(k % 2, v[4], v[3])
    return v[5] + amp * (
        wave(d[:, None] + duration[:, None] * grid * 0.5, v[6], v[7], kind) @ weight
    )


def estimate(q, kind="disc", init=None, constant=False, same=False, gaussian=False):
    init = (
        np.array(
            [
                0.0,
                0.0,
                start()[2] * 1.0e12,
                0.39,
                0.39,
                0.0,
                7.5 if kind == "gauss" else 19.0,
                0.14 if kind == "disc" else 0.86,
            ]
        )
        if init is None
        else init.copy()
    )
    vary = np.ones(len(init), bool)
    if kind in ("gauss", "cos"):
        vary[7] = False
    if constant:
        vary[2] = False
        init[2] = 0.0
    if same:
        vary[4] = False
    lo = np.array([-150.0, -250.0, -65.0, 0.0, 0.0, -0.1, 3.0, 0.001])
    hi = np.array([150.0, 250.0, 65.0, 1.0, 1.0, 0.1, 60.0, 0.999])

    def pack(z):
        v = init.copy()
        v[vary] = z
        if same:
            v[4] = v[3]
        return v

    t, dt, y, err = [q[k].to_numpy() for k in ["t", "dt", "loss", "error"]]

    def cost(z):
        pred = prediction(t, dt, pack(z), kind)
        r = (pred - y) / err
        return r if gaussian else np.sign(r) * np.sqrt(5 * np.log1p(r * r / 4.0))

    # Absolute steps avoid numerical loss from differencing phases of
    # hundreds of thousands of cycles at nearly zero parameter offsets.
    def jac(z):
        d = (
            np.eye(len(z))
            * (np.array([0.001, 0.0003, 0.0003, 0.00005, 0.00005, 0.00005, 0.001, 0.0001])[vary])
        )
        return np.stack([(cost(z + k) - cost(z - k)) / (2 * np.max(k)) for k in d], 1)

    fit = least_squares(
        cost,
        init[vary],
        jac=jac,
        bounds=(lo[vary], hi[vary]),
        x_scale="jac",
        ftol=1.0e-9,
        max_nfev=160,
    )
    v = pack(fit.x)
    cv = np.zeros((8, 8))
    cv[np.ix_(vary, vary)] = np.linalg.pinv(fit.jac.T @ fit.jac)
    return v, 2 * fit.cost, cv


def features(q, v, kind):
    z = q.copy()
    z["d"], z["k"] = distances(z.t.to_numpy(), *eph(v))
    z["pred"] = prediction(z.t.to_numpy(), z.dt.to_numpy(), v, kind)
    z["null"] = 5 * np.log1p(0.25 * ((z.loss - v[5]) / z.error) ** 2)
    z["cost"] = 5 * np.log1p(0.25 * ((z.loss - z.pred) / z.error) ** 2)
    z["gain"] = z.null - z.cost
    z["res"] = z.loss - z.pred
    z["w"] = 1 / z.error**2
    z["prod"] = (z.pred - v[5]) * (z.loss - v[5]) * z.w
    z["power"] = (z.pred - v[5]) ** 2 * z.w
    x = z.groupby("visit").agg(
        t=("t", "median"),
        d=("d", lambda a: a.iloc[np.argmin(abs(a))]),
        k=("k", "first"),
        exp=("pred", "max"),
        loss=("loss", "max"),
        gain=("gain", "sum"),
        xy=("prod", "sum"),
        xx=("power", "sum"),
        cost=("cost", "sum"),
    )
    x["Sn"] = x.xy / x.xx.clip(lower=1.0e-15) ** 0.5
    x["day"] = x.t / DAY
    return z, x


def evaluate(q):
    collected = []
    for kind in ("gauss", "disc", "cos", "flat"):
        for same in (False, True):
            v, j, cv = estimate(q, kind, same=same)
            s = np.sqrt(cv.diagonal())
            row = dict(kind=kind, same=same, t=eph(v)[0], p=eph(v)[1], dp=eph(v)[2], cost=j)
            row.update({"v" + str(i): t for i, t in enumerate(v)})
            collected.append(row)
            print(kind, same, round(j, 2), np.round(v, 5), s[:3].round(4), flush=True)
    return pd.DataFrame(collected)


def points(r):
    return np.array([r["v" + str(i)] for i in range(8)])


def assess(q, x, group, code):
    values = []
    v = points(x)
    before = prediction(q.t.to_numpy(), q.dt.to_numpy(), v, x.kind)
    for key in np.unique(group):
        test = group == key
        # The fitted period family saw the full data. These estimates
        # characterize uncertainty conditional on that family.
        z, _, _ = estimate(q[~test], x.kind, v, same=x.same)
        a = q[test]
        pred = prediction(a.t.to_numpy(), a.dt.to_numpy(), z, x.kind)
        gain = (
            5 * np.log1p(0.25 * ((a.loss - z[5]) / a.error) ** 2)
            - 5 * np.log1p(0.25 * ((a.loss - pred) / a.error) ** 2)
        ).sum()
        values.append(
            dict(
                method=code,
                label=key,
                n=test.sum(),
                day=q.t[test].mean() / DAY,
                gain=gain,
                predicted=max(before[test]),
                **{"v" + str(i): b for i, b in enumerate(z)},
            )
        )
    out = pd.DataFrame(values)
    sample = out[["v" + str(i) for i in range(8)]].to_numpy()
    err = np.std(sample, axis=0) * np.sqrt(len(sample) - 1)
    print(
        code,
        len(out),
        "jack",
        err.round(5),
        "predicted gain",
        round(out.gain.sum(), 1),
        "min",
        round(out.gain.min(), 2),
        flush=True,
    )
    return out


def clock():
    q = measured(series(target()))
    data = evaluate(q)
    data.to_csv(P / "times.csv", index=False)
    # Equal-depth Gaussian is a smooth low-dimensional approximation
    # and exposes phase uncertainty without unstable geometric parameters.
    r = data[data.same & data.kind.eq("gauss")].iloc[0]
    v = points(r)
    _, _, cov = estimate(q, r.kind, v, same=r.same)
    blocks = []
    t = q.t.to_numpy() / DAY
    for code, g in [
        ("campaign", np.cumsum(np.r_[True, np.diff(t) > 5.0])),
        ("yearhalf", np.floor(t / 182.625)),
    ]:
        a = assess(q, r, g, code)
        blocks.append(a)
    b = pd.concat(blocks, ignore_index=True)
    b.to_csv(P / "intervals.csv", index=False)
    np.save(P / "curvature.npy", cov)
    fixed = []
    for i in (1, 2, 4, 6, 8, 9):
        v2, j, _ = estimate(q[q.af.ne(i)], "gauss", v, same=True)
        fixed.append(v2[:3])
    print("drop CCD", np.array(fixed).round(4))
    for gaussian in (True, False):
        z, j, cv = estimate(q, "gauss", v, same=True, gaussian=gaussian)
        print("least squares", gaussian, z.round(5), np.sqrt(cv.diagonal()).round(4))
    print(
        "clock lock",
        [
            (f.name, __import__("hashlib").sha256(f.read_bytes()).hexdigest()[:16])
            for f in [P / "times.csv", P / "intervals.csv", P / "curvature.npy"]
        ],
    )

    assert np.max(abs(np.array(eph(v)) - np.array(seal["epoch"])) / [0.05, 1.0e-7, 1.0e-14]) < 1.0
    z, x = features(q, v, "gauss")
    print("predicted well-sampled losses", sum(x.Sn > 3), "of", len(x))
    print("gain", x.gain.sum())
    print("ephemeris", eph(v))


def locked():
    path = HERE / "prediction.json"
    data = path.read_text(encoding="utf8").replace("\r\n", "\n")
    assert (
        sha256(data.encode()).hexdigest()
        == "e07a7c775055fc88c6dafe5e8511d0b65eee984e79cea23b9f3c6d2f8bad47e4"
    )
    return json.loads(data)


seal = locked()


if __name__ == "__main__":
    clock()
