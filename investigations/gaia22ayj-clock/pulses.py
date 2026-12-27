"""Test a frozen optical clock, with one arbitrary baseline per WISE visit."""

import json

import numpy as np
import pandas as pd
from model import BASE, HERE, basis, clock
from reserve import nodes

FORECAST = json.loads((HERE / "forecast.json").read_text())


def samples(t, key="reported", size=7):
    terms = []
    for (x, q), w in nodes(FORECAST, key, size):
        terms.append(w * basis(clock(t, x, q), 7.7, BASE + 0.001 * x, 2)[:, 1:])
    return sum(terms)


def ledger(band=1, reserve=False, signal=False):
    from infrared import ROOT, frames

    t = str(int(reserve))
    df = pd.read_csv(ROOT / f"ayj-{band}-control-{t}.csv")
    raw = frames("ayj", reserve, band)
    assert (df.scan.to_numpy() == raw.scan_id.to_numpy()).all()
    assert (df.frame.to_numpy() == raw.frame_num.to_numpy()).all()
    df["saa"] = raw.saa_sep.to_numpy()
    df["visit"] = (df.t.diff() > 5).cumsum()
    if signal:
        a = pd.read_csv(ROOT / f"ayj-{band}-signal-{t}.csv")
        assert np.array_equal(a.t, df.t)
        df = df.join(a[["ayj", "ayj_sigma", "ayj_transfer", "fixed"]])
    return df


def stats(d, k, key="reported", saa=0, injected=None):
    mask = (d.saa > saa) & d[k].notna()
    a = d[mask]
    v, ix = np.unique(a.visit, return_inverse=True)
    t = a.t.to_numpy()
    y = a[k].to_numpy()
    if injected is not None:
        y = y[:, None] + injected[mask]
    X = samples(t, key)
    # Use a common sky-noise weight for all stars in a frame. No
    # target photometry enters the noise scale or visit partition.
    e = 4 * a.rms.to_numpy()
    B = np.eye(len(v))[ix]
    W = B / e[:, None]
    M = (np.eye(len(t)) - W @ np.linalg.pinv(W)) / e
    H, z = M @ X, M @ y
    gram = np.einsum("ti,tj,tv->vij", H, H, B)
    sy = np.einsum("ti,t...,tv->vi...", H, z, B)
    return gram, sy, v, len(a)


def rotate(n, size=4096, seed=818):
    angle = np.random.default_rng(seed).uniform(0, 2 * np.pi, (size, n))
    mat = np.zeros((size, n, 4, 4))
    for m in [1, 2]:
        i = 2 * m - 2
        mat[:, :, i, i] = mat[:, :, i + 1, i + 1] = np.cos(angle * m)
        mat[:, :, i, i + 1] = np.sin(angle * m)
        mat[:, :, i + 1, i] = -mat[:, :, i, i + 1]
    return mat


def score(args, coef=None, reps=4096):
    g, b, v, n = args
    A, y = g.sum(axis=0), b.sum(axis=0)
    c = np.linalg.solve(A, y) if coef is None else np.array(coef)
    gain = 2 * c @ y - c @ A @ c
    delete = (
        np.linalg.solve(A - g, (y - b)[:, :, None])[:, :, 0]
        if coef is None
        else np.broadcast_to(c, b.shape)
    )
    left = np.sum(delete * (2 * (y - b) - np.einsum("vij,vj->vi", A - g, delete)), axis=1)
    vals = {
        "n": n,
        "visits": len(v),
        "gain": gain,
        "coef": c.tolist(),
        "delete": left.tolist(),
        "terms": (2 * b @ c - np.einsum("i,vij,j->v", c, g, c)).tolist(),
    }
    if coef is None:
        vals["jk_sigma"] = (delete.std(axis=0) * np.sqrt(len(v) - 1)).tolist()
    if reps:
        R = rotate(len(v), reps, seed=818 if coef is None else 819)
        a = (R.swapaxes(-1, -2) @ g @ R).sum(axis=1)
        s = np.einsum("rvij,vi->rj", R, b)
        u = (
            np.linalg.solve(a, s[:, :, None])[:, :, 0]
            if coef is None
            else np.broadcast_to(c, s.shape)
        )
        null = np.sum(u * (2 * s - np.einsum("rij,rj->ri", a, u)), axis=1)
        count = int((null >= gain - 1.0e-9).sum())
        vals.update(count=count, reps=reps, p=(1 + count) / (1 + reps), q99=np.percentile(null, 99))
    return vals


def short(val):
    return np.round([val["n"], val["gain"], val["p"], min(val["delete"]), *val["coef"]], 4)


def control(d):
    cols = [k for k in d if k.startswith(("ring", "J", "bright")) and "_" not in k]
    out = {}
    for k in cols:
        if ((d.saa > 0) & d[k].notna()).sum() < 40:
            continue
        a = score(stats(d, k))
        out[k] = a
        if not k.startswith("J") or a["p"] < 0.05:
            print(k, short(a))
    print("control counts", len(out), sum(z["p"] <= 0.01 for z in out.values()))


def inject(d, n=256):
    """Real off-star scenes. Vary phase/peak ratio, not the fitted Fourier shape."""
    rg = np.random.default_rng(928)
    t = d.t.to_numpy()[:, None]
    x, q = FORECAST["grid"]["reported"][0][:2]
    gains = {amp: [] for amp in (0, 15, 30, 45)}
    for j in range(1, 8):
        k = f"ring{j}"
        phi = rg.uniform(size=n)
        ratio = rg.uniform(0.4, 1.0, size=n)

        def pulses(p, ratio=ratio):
            return np.exp(-0.5 * (((p + 0.5) % 1 - 0.5) / 0.09) ** 2) + ratio * np.exp(
                -0.5 * (((p - 0.02) % 1 - 0.5) / 0.11) ** 2
            )

        span = np.ptp(pulses(np.arange(1000)[:, None] / 1000), axis=0)
        signal = sum(pulses(clock(t, x, q) + phi + s * 7.7 / BASE) for s in (-1 / 3, 0, 1 / 3)) / 3
        signal *= 2 * d[k + "_transfer"].to_numpy()[:, None] / span
        g, b, v, _ = stats(d, k, injected=signal)
        r = rotate(len(v), size=1023, seed=928 + j)
        R = np.concatenate([np.broadcast_to(np.eye(4), (1, len(v), 4, 4)), r])
        a = (R.swapaxes(-1, -2) @ g @ R).sum(axis=1)
        # Whiten per phase rotation to re-fit all four amplitudes.
        mat = np.linalg.inv(np.linalg.cholesky(a)) @ R.transpose(0, 3, 1, 2).reshape(len(R), 4, -1)
        base = stats(d, k)[1][:, :, None]
        for amp, results in gains.items():
            rhs = (base + amp * (b - base)).reshape(-1, n)
            z = np.sum((mat.reshape(-1, len(v) * 4) @ rhs).reshape(len(R), 4, n) ** 2, axis=1)
            results.append(np.mean((z >= z[0] - 1.0e-10).mean(axis=0) <= 0.01))
    for amp, r in gains.items():
        print(amp, np.round(r, 3), np.mean(r))


if __name__ == "__main__":
    d = ledger()
    control(d)
    inject(d)
