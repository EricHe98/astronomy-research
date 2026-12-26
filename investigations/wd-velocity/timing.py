"""Blind velocity screen and alias tests. Times in TAI seconds within a visit."""

import sys

import numpy as np
import pandas as pd
from archive import P, sha


def valid(x):
    return x.loc[x.good].drop_duplicates("t", keep=False).sort_values("t")


def pairs(x):
    t = x.t.to_numpy()
    return np.where(np.triu((abs(t[:, None] - t) <= 5400) & (abs(t[:, None] - t) > 1), k=1))


def calibrate(pilot, ctags):
    # One mean absolute pair residual per control star, converted using its
    # Gaussian expectation. The pair median is a separate heavy-tail check.
    res = []
    physical = []
    for _, q in pilot[pilot.tag.isin(ctags)].groupby("tag"):
        x = valid(q)
        i, j = pairs(x)
        if not len(i):
            continue
        v = x.v.to_numpy()
        w = x.err.to_numpy()
        d = np.abs(v[i] - v[j])
        base = np.sqrt(w[i] ** 2 + w[j] ** 2 + 2 * 15**2)
        res.append(d / base)
        physical.append(d / np.sqrt(2))
    allz = np.concatenate(res)
    factor = max(
        1.0, np.median(allz) / 0.67448975, np.mean([np.mean(t) for t in res]) * np.sqrt(np.pi / 2)
    )
    return dict(
        scale=float(factor),
        stars=len(res),
        pairs=len(allz),
        median=float(np.median(allz)),
        p95=float(np.quantile(allz, 0.95)),
        empirical_kms=float(np.median(np.concatenate(physical)) / 0.67448975),
    )


def screen(data, scale, need=3):
    x = valid(data)
    v = x.v.to_numpy()
    t = x.t.to_numpy()
    e = scale * np.hypot(x.err.to_numpy(), 15)
    i, j = pairs(x)
    z = dict(n=len(data), good=len(t), pairs=len(i), swing=0.0, score=0.0, reverse=0.0, alert=False)
    if not len(i):
        return z
    delta = abs(v[i] - v[j])
    sn = delta / np.hypot(e[i], e[j])
    usable = np.array(
        [
            np.count_nonzero(np.abs(t - (t[left] + t[r]) / 2) < 3 * 3600) >= need
            for left, r in zip(i, j)
        ]
    )
    order = np.argmax(np.minimum(sn / 4, delta / 180) * usable)
    left, r = i[order], j[order]
    z.update(
        swing=float(delta[order]),
        score=float(sn[order]),
        elapsed=(t[r] - t[left]) / 60,
        alert=bool(np.any(usable & (delta >= 180) & (sn >= 4))),
    )
    for k in range(1, len(t) - 1):
        a = np.where((t < t[k]) & (t > t[k] - 5400))[0]
        b = np.where((t > t[k]) & (t < t[k] + 5400))[0]
        if len(a) * len(b) == 0:
            continue
        q = (v - v[k]) / np.hypot(e, e[k])
        z["reverse"] = max(
            z["reverse"], max(min(max(sign * q[a]), max(sign * q[b])) for sign in [1, -1])
        )
    return z


def band(t, s, v, e, periods):
    # Weighted least squares eliminating the zero point. Exposure average
    # of sine and cosine, with the same amplitude ceiling at all aliases.
    w = e**-2
    y = v - w @ v / w.sum()
    phase = 2 * np.pi / periods[:, None] * (t - t[0])[None, :] / 60
    att = np.sinc(s[None, :] / (periods[:, None] * 60))
    co = att * np.cos(phase)
    si = att * np.sin(phase)
    co -= (co @ w / w.sum())[:, None]
    si -= (si @ w / w.sum())[:, None]
    A = (co**2) @ w
    B = (si**2) @ w
    D = (co * si) @ w
    g = co @ (w * y)
    h = si @ (w * y)
    det = A * B - D**2
    # Tiny ridge to avoid near-zero rank for exceptional cadences.
    det = np.maximum(det, 1e-25)
    u = (B * g - D * h) / det
    z = (A * h - D * g) / det
    amp = np.hypot(u, z)
    # A circular orbit about a 1.44 solar mass companion, negligible
    # visible mass, edge on. At the boundary solve constrained LS.
    cap = (2 * np.pi * 1.3271244e11 * 1.44 / (60 * periods)) ** (1 / 3)
    j = np.flatnonzero(amp > cap)
    if len(j):
        lo = np.zeros(len(j))
        hi = np.hypot(g[j], h[j]) / cap[j]
        for _ in range(24):
            lagrange = (lo + hi) / 2
            m = (A[j] + lagrange) * (B[j] + lagrange) - D[j] ** 2
            a = ((B[j] + lagrange) * g[j] - D[j] * h[j]) / m
            b = ((A[j] + lagrange) * h[j] - D[j] * g[j]) / m
            too = np.hypot(a, b) > cap[j]
            lo = np.where(too, lagrange, lo)
            hi = np.where(too, hi, lagrange)
        u[j] = a
        z[j] = b
    chi = (y * y) @ w - 2 * (u * g + z * h) + u * u * A + 2 * u * z * D + z * z * B
    return np.maximum(chi, 0), np.hypot(u, z)


def orbit(data, scale=1.0, coherent=False):
    x = valid(data)
    t, s, v, e = x[["t", "s", "v", "err"]].to_numpy().T
    if not coherent:
        e = np.hypot(e, 15) * scale
    # For DR20 screening use only within-night information: a common
    # frequency, independent amplitudes, phases and zero points. Optimistic
    # bound for every period, never a phase-connected orbit.
    groups = (
        [np.arange(len(x))]
        if coherent
        else np.split(np.arange(len(x)), 1 + np.where(np.diff(t) > 6 * 3600)[0])
    )
    groups = [g for g in groups if len(g) >= 3]
    if not groups:
        return {}
    n = max(4096, int(np.ceil(max(np.ptp(t[g]) for g in groups) / 60 * (1 / 18 - 1 / 360) * 25)))
    periods = 1 / np.linspace(1 / 360, 1 / 18, n)
    total = np.zeros(n)
    simple = 0.0
    flat = 0.0
    amps = []
    for g in groups:
        chi, amp = band(t[g], s[g], v[g], e[g], periods)
        total += chi
        amps.append(amp)
        A = np.column_stack((np.ones(len(g)), (t[g] - t[g[0]]) / 3600)) / e[g, None]
        y = v[g] / e[g]
        simple += np.linalg.norm(y - A @ np.linalg.lstsq(A, y, rcond=None)[0]) ** 2
        flat += np.linalg.norm(y - A[:, :1] @ np.linalg.lstsq(A[:, :1], y, rcond=None)[0]) ** 2

    def idx(group):
        return int(np.argmin(np.where(group, total, np.inf)))

    a = idx(periods < 60)
    b = idx(periods >= 60)
    return dict(
        best=float(periods[total.argmin()]),
        fast=float(periods[a]),
        long=float(periods[b]),
        chi=float(total[a]),
        slowchi=float(total[b]),
        trend=float(simple),
        constant=float(flat),
        gap=float(min(total[b], simple) - total[a]),
        K=float(np.median([y[a] for y in amps])),
        dof=sum(len(g) - 3 for g in groups) - 1,
        blocks=len(groups),
    )


def run(mode):
    from controls import mmt

    q = pd.read_parquet(P / "sample.parquet")
    pilot = pd.read_csv(P / "pilot_measured.csv")
    cal = calibrate(pilot, q.loc[q["set"] == "control", "tag"])
    print(cal)
    scale = cal["scale"]
    frames = [pd.read_csv(P / (mode + "_measured.csv"))]
    if mode == "pilot":
        frames.append(pd.read_csv(P / "legacy_measured.csv"))
        print("Independent period scan", [(k, orbit(x, coherent=True)["best"]) for k, x in mmt()])
    records = []
    for key, g in pd.concat(frames).groupby("tag"):
        z = screen(g, scale)
        records.append(dict(tag=key, **z, **(orbit(g, scale) if z["alert"] else {})))
    result = pd.DataFrame(records)
    f = P / (mode + "_scores.csv")
    result.to_csv(f, index=False, lineterminator="\n")
    print("Frozen", sha(f))
    b = result.merge(q[["tag", "set", "source_id"]].drop_duplicates(), how="left")
    b["set"] = b["set"].fillna("legacy")
    print(
        b.groupby("set").agg(
            stars=("tag", "size"),
            alerts=("alert", "sum"),
            usable=("good", lambda t: (t >= 3).sum()),
        )
    )
    print(b[b.alert | (b["set"].isin(["long", "legacy"]))].round(3).to_string(index=False))
    if mode == "pilot":
        rows = []
        for (key, j), d in pd.read_csv(P / "injected.csv").groupby(["tag", "trial"]):
            z = screen(d, scale)
            rows.append(dict(tag=key, trial=j, **z, **(orbit(d, scale) if z["alert"] else {})))
        m = pd.DataFrame(rows)
        m.to_csv(P / "recovery.csv", index=False, lineterminator="\n")
        print(
            m.groupby("trial").agg(
                total=("good", "size"),
                usable=("good", lambda x: (x >= 3).sum()),
                alerts=("alert", "sum"),
                preferred=("best", lambda x: (x < 60).sum()),
                unique_fast=("gap", lambda x: (x >= 12).sum()),
            )
        )


if __name__ == "__main__":
    run(sys.argv[1])
