"""Local differential indices. Time is BJD(TCB) minus 2455197.5."""

import numpy as np
import pandas as pd

P = 241.54
T0 = 2449439.7 - 2455197.5


def benchmark(t, y):
    t = np.asarray(t)
    y = np.asarray(y)
    idx = np.isfinite(t + y)
    t, y = t[idx], y[idx]
    t = t - t.mean()
    # Equal-transit two-harmonic least-squares power, constant included.
    f = np.arange(0.1, 2.0, 1 / (10 * np.ptp(t)))
    z = y - np.mean(y)
    out = []
    for batch in np.array_split(f, 80):
        u = (2 * np.pi) * batch[:, None] * t
        x = np.stack([np.ones_like(u), np.cos(u), np.sin(u), np.cos(2 * u), np.sin(2 * u)], axis=1)
        xy = x @ z
        coef = np.linalg.solve(x @ x.transpose(0, 2, 1), xy[..., None])[..., 0]
        out.extend((xy * coef).sum(axis=1) / (z @ z))
    i = np.argmax(out)
    return float(1 / f[i]), float(out[i])


CENTER = {"rp": 45.36, "bp": 18.46}  # GaiaXPy DR4 v461zv198u, 971 and 577 nm
GRID = np.arange(-4.0, 4.01, 0.5)


def v(s):
    return np.array(
        [
            float(x) if x.strip() not in ("", "null") else np.nan
            for x in str(s).strip("()").split(",")
        ]
    )


def line(row, b):
    get = lambda name: getattr(row, b + "_" + name)
    if pd.isna(get("ccd_proc_flags")):
        return None
    flags = int(get("ccd_proc_flags"))
    if get("ccd_info_flags") or flags & (1 + 2 + 4 + 16 + 64 + 512) or get("gate") == 5:
        return None
    u = v(get("pseudo_wavelength")) - CENTER[b]
    if len(u) != 60 or not np.isfinite(u).all() or not np.all(np.diff(u) > 0):
        return None
    f, e = v(get("flux")), v(get("flux_error"))
    used = (u > -5.05) & (u < 5.05)
    mask = get("masked_samples")
    if pd.notna(mask) and np.any(used[v(mask).astype(int)]):
        return None
    if np.any(used & (~np.isfinite(f + e) | (e <= 0) | (f <= 0))):
        return None
    if np.median(f[used] / e[used]) < 8 or u[0] > -4 or u[-1] < 4:
        return None
    # Four-pixel charge-injection plateaux may not be flagged (DR4 §19.10.3).
    # Require both sharp edges. No global cut on feature strength.
    for i in range(1, len(u) - 4):
        if u[i] > 4 or u[i + 3] < -4:
            continue
        if min(f[i : i + 4]) > 2 * max(f[i - 1], f[i + 4], 0):
            return None
    return np.interp(GRID, u, f)


def spectra(d, b):
    return np.array(
        [
            x if (x := line(row, b)) is not None else np.full(len(GRID), np.nan)
            for row in d.itertuples()
        ]
    )


def reference(y):
    return np.nanmedian(y / np.mean(y, axis=1)[:, None], axis=0)


def index(y, ref, width=1.5):
    # Relative to pseudo-continuum interpolated in log flux after dividing
    # by a response template from unrelated neighbouring stars.
    z = np.log(y / ref)
    side = abs(GRID) >= 2.5
    x = GRID[side]
    a = z[:, side].mean(1)
    c = (z[:, side] @ x) / (x @ x)
    q = np.exp(z - a[:, None] - c[:, None] * GRID) - 1
    return q[:, abs(GRID) <= width].mean(1), np.exp(a), c


def group(p):
    d = p.sort_values("t").copy()
    d["gnum"] = (d.t.diff() > 1).cumsum()
    q = d.groupby("gnum").median(numeric_only=True)
    q["cycle"] = np.floor((q.t - T0) / P).astype(int)
    return q


def fit(x, y):
    u = x - x.mean()
    b = u @ y / (u @ u)
    return np.array([np.mean(y) - b * np.mean(x), b])


def evaluate(q, name="rp", n=19999, seed=492, common=None):
    w = q.dropna(subset=["g", name])
    x = w.g.to_numpy()
    y = w[name].to_numpy()
    if len(x) < 5 or np.median(y) <= 0:
        return {}
    # A common reporting unit. It cancels from the forecast test.
    med = np.median(y) if common is None else common
    y = y / med
    x = x - np.median(x)
    cycles = w.cycle.to_numpy()
    a, b = fit(x, y)
    drops = []
    for c in np.unique(cycles):
        s = cycles != c
        if np.ptp(x[s]) > 0:
            drops.append(fit(x[s], y[s])[1])
    drops = np.array(drops)
    sigma = np.std(drops) * np.sqrt(len(drops) - 1)
    rng = np.random.default_rng(seed)
    yc = y - y.mean()
    u = x - x.mean()
    perm = rng.permuted(np.tile(u, (n, 1)), axis=1)
    count = (np.abs(perm @ yc) >= abs(u @ yc) - 1e-13).sum()
    r = dict(
        n=len(y),
        span=np.ptp(x),
        contrast=med,
        scatter=1.4826 * np.median(abs(y - np.median(y))),
        slope_pp=100*b*med, level12=100*med*(a+b*(12-w.g.median())),
        slope=b,
        jack=sigma,
        bottom=drops.min(),
        top=drops.max(),
        p=(1 + count) / (1 + n),
        hits=count,
    )
    train = cycles < 35
    if min(train.sum(), (~train).sum()) >= 3:
        a0, b0 = fit(x[train], y[train])
        a1, b1 = fit(x[~train], y[~train])
        pred = a0 + b0 * x[~train]
        r.update(
            early=train.sum(),
            b0=b0,
            b1=b1,
            loss=np.mean((pred - y[~train]) ** 2),
            constant=np.mean((y[train].mean() - y[~train]) ** 2),
        )
    return r


def run_injections(samples, ref, times, trial=256):
    """Preserve control time blocks and real spectra, inject a continuum
    fade and vary the central line contribution before estimating indices."""
    y = samples.copy()
    full = index(y, ref)
    d = pd.DataFrame(dict(t=times, rp=full[0])).dropna().sort_values("t")
    d["group"] = (d.t.diff() > 1).cumsum()
    if len(d) < 8:
        return None
    # Decompose the observed mean into a local continuum plus an empirical
    # excess. Keep individual departures, including response scatter.
    model = np.exp(np.nanmedian(full[2]) * GRID) * ref
    feature = reference(y) / model
    feature /= np.exp(np.mean(np.log(feature[abs(GRID) >= 2.5])))
    line = np.where(abs(GRID) <= 2, feature - 1, 0)
    results = {}
    for label, power in [("fixed_ratio", 0), ("steady_line", 1), ("extra_extinction", -1)]:
        rng = np.random.default_rng(104)
        n = 0
        bt = []
        npass = 0
        for j in range(trial):
            groups = d.group.to_numpy()
            g0 = rng.choice([0.0, 0.5, 1.0], size=groups.max() + 1, p=[0.55, 0.30, 0.15])
            g = g0[groups]
            scale = 10 ** (-0.4 * g[:, None])
            f = y[d.index] * scale * (1 + line * scale ** (-power)) / (1 + line)
            z = index(f, ref)[0]
            # Permutations can reuse the observed schedule. Threshold
            # here tests slope alone. Temporal prediction is additional.
            w = np.array([np.median(z[groups == i]) for i in range(len(g0))])
            if np.ptp(g0) < 0.4 or len(w) < 8:
                continue
            n += 1
            u = g0 - g0.mean()
            v = w - w.mean()
            boot = rng.permuted(np.tile(u, (999, 1)), axis=1)
            p = (1 + (abs(boot @ v) >= abs(u @ v) - 1e-13).sum()) / 1000
            npass += int(p < 0.01 and (power == 0 or (u @ v) * power > 0))
            bt.append(fit(g0, w)[1] / np.median(w))
        results[label] = (n, npass, float(np.median(bt)))
    return results
