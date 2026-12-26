"""Reproduce the original ZTF-only forecasts without touching either holdout."""

import json

import numpy as np
import pandas as pd
from archive import HERE, J, ground, sha256
from scipy.linalg import lstsq
from scipy.optimize import minimize

# The initial search peaks at the second harmonic. The reference frequency
# and the time pivot merely define coordinates for the nonlinear fit.
F = 50.42062950703
MID = 593.3796819410951
SPAN = 2751.777109536616
DIGEST = "2ce7cd492caefd935b5473ac99dccdd6246648cdf89dcf6d5b9d1b1ff46099c6"


def lock():
    raw = (HERE / "forecasts.json").read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def flux(a):
    t, m, e, band, oid = a
    year = np.floor((t + 150) / 365.25).astype(int)
    y = np.empty_like(m)
    w = np.empty_like(m)
    for j in np.unique(oid):
        q = oid == j
        m0 = m[q]
        f = 10 ** (-0.4 * (m0 - np.median(m0)))
        u = year[q]
        for k in np.unique(u):
            same = u == k
            if same.sum() >= 10:
                f[same] /= np.median(f[same])
        sig = np.maximum(0.009, e[q] * 0.921)
        rms = max(0.009, np.median(sig), 1.4826 * np.median(abs(f - 1)))
        y[q] = np.clip(f - 1, -4 * rms, 4 * rms)
        w[q] = 1 / np.hypot(0.65 * rms, sig)
    w = np.minimum(w, 3 * np.median(w))
    y -= np.average(y, weights=w * w)
    return year, y, w


def adjustment(x, which, cut):
    if which == "linear":
        return x * 0.0
    if which == "jump":
        return (x > cut).astype(float)
    if which == "break":
        return np.maximum(x - cut, 0.0)
    if which == "quadratic":
        return x * x
    raise ValueError(which)


def fit(d, f, mid, span, label, which, cut=0.0, nh=4, omit=True):
    t = d.time.to_numpy()
    yr, y, w = flux(d[["time", "mag", "magerr", "code", "sid"]].to_numpy(float).T)
    exp = d.exptime.to_numpy()
    x = (t - mid) / span
    b0 = ((t - mid) * f) % 1
    night = np.unique(np.floor(t - 0.8), return_inverse=True)[1]
    w /= np.sqrt(np.maximum(1, np.bincount(night)[night] / 10.0))
    group = np.unique(np.column_stack([yr, d.sid]), axis=0, return_inverse=True)[1]
    offset = adjustment(x, which, cut)
    h = np.arange(1, nh + 1)
    smearing = np.sinc(exp[:, None] * (f / 86400) * h)

    def solve(use):
        c = group[use]
        wt = w[use] ** 2
        den = np.maximum(np.bincount(c, weights=wt), 1.0e-10)

        def demean(v):
            return v - np.bincount(c, weights=v * wt)[c] / den[c]

        b = demean(y[use]) * w[use]

        def calc(v, final=False):
            phase = b0[use] + x[use] * v[0] + (0.0 if len(v) == 1 else offset[use] * v[1])
            angle = 2 * np.pi * phase[:, None] * h
            mat = np.column_stack([np.cos(angle) * smearing[use], np.sin(angle) * smearing[use]])
            mat = np.column_stack([demean(s) for s in mat.T]) * w[use, None]
            coef = lstsq(mat, b, lapack_driver="gelsy", check_finite=False)[0]
            resid = b - mat @ coef
            loss = resid @ resid
            if final:
                return float(loss), coef
            return loss

        if which == "linear":
            bounds = [(-0.45, 0.45)]
        else:
            bounds = [(-0.45, 0.45), (-0.3, 0.3) if which == "jump" else (-0.8, 0.8)]
        guesses = (
            [[0.0]] if len(bounds) == 1 else [[0.0, 0.0], [0.0, -0.2], [0.05, -0.42], [-0.05, 0.20]]
        )
        z = min(
            (minimize(calc, g, method="L-BFGS-B", bounds=bounds) for g in guesses),
            key=lambda z: z.fun,
        )
        if not z.success:
            raise RuntimeError(z.message)
        loss, coeff = calc(z.x, True)
        return dict(
            loss=loss,
            df=float(z.x[0]),
            q=float(z.x[1]) if len(bounds) > 1 else 0.0,
            coef=coeff.tolist(),
        )

    model = solve(np.ones(len(t), bool))
    model.update(
        f=f,
        mid=mid,
        span=span,
        cut=float(cut),
        which=which,
        label=label,
        n=len(d),
        nh=nh,
        start=float(t.min()),
        stop=float(t.max()),
    )
    if omit:
        model["jack"] = [solve(yr != v) for v in np.unique(yr)]
    return model


def report(z):
    p = 86400 / (z["f"] + z["df"] / z["span"])
    scale = -2 * (p / (z["span"] * 86400)) ** 2 * 1e12
    j = z.get("jack", [])

    def jack(k):
        return np.std([v[k] for v in j]) * np.sqrt(len(j) - 1) if j else np.nan

    return {
        **{k: z[k] for k in ["label", "n", "which", "nh", "cut", "loss", "df", "q"]},
        "period": p,
        "se_p": p**2 * jack("df") / (z["span"] * 86400),
        "rate": z["q"] * scale if z["which"] == "quadratic" else np.nan,
        "se_rate": abs(scale) * jack("q") if z["which"] == "quadratic" else np.nan,
    }


def run():
    d, f, mid, span = ground(), F, MID, SPAN
    c = d[d.clean]
    v = []
    models = {}
    for label, b in [("clean", c), ("all", d), ("g", c[c.code == 1]), ("r", c[c.code == 2])]:
        for which in ["linear", "quadratic"]:
            z = fit(b, f, mid, span, label, which)
            models[label + "_" + which] = z
            v.append(report(z))
    for nh in [2, 3, 5, 6]:
        for which in ["linear", "quadratic"]:
            z = fit(c, f, mid, span, "shape", which, nh=nh)
            v.append(report(z))
    times = c.time.to_numpy()
    y = np.floor((times + 150) / 365.25)
    for mode in ["jump", "break"]:
        trials = []
        for k in np.unique(y)[:-1]:
            cut = (0.5 * (times[y <= k].max() + times[y > k].min()) - mid) / span
            z = fit(c, f, mid, span, "clean", mode, cut, omit=False)
            trials.append(z)
            v.append(report(z))
        best = min(trials, key=lambda r: r["loss"])
        models["clean_" + mode] = fit(c, f, mid, span, "clean", mode, best["cut"])
    table = pd.DataFrame(v)
    table.to_csv(J / "fits.csv", index=False)
    expected = lock()
    assert set(models) == set(expected)
    for key, z in models.items():
        ref = expected[key]
        for k in ["f", "mid", "span", "start", "stop", "cut", "nh", "n"]:
            np.testing.assert_allclose(z[k], ref[k], atol=1e-8, rtol=0)
        for i, j in zip([z, *z["jack"]], [ref, *ref["jack"]], strict=True):
            # Optimizers can stop at slightly different points across machines.
            np.testing.assert_allclose(
                [i["df"], i["q"], *i["coef"]], [j["df"], j["q"], *j["coef"]], atol=3e-5, rtol=0
            )
    print("All ten forecasts and their year omissions agree with", DIGEST)
    print(table[table.which.eq("quadratic")].round(6).to_string(index=False))


if __name__ == "__main__":
    run()
