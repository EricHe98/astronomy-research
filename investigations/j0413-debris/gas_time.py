"""Retrospective tests of the automated interacting-binary classification."""

import json

import numpy as np
import pandas as pd
from astropy.timeseries.periodograms.lombscargle.implementations.utils import trig_sum
from gas_spx import P


def optical(seed=4201, repeats=199):
    a = pd.read_csv(P / "ztf.csv")
    b = a[a.catflags == 0].copy()
    b["delta"] = b.mag - b.groupby("oid").mag.transform("median")
    t = b.hjd.values - b.hjd.min()
    nights, idx = np.unique(np.floor(b.mjd), return_inverse=True)
    y = b.delta.to_numpy()
    report = dict(
        all=len(a),
        clean=len(b),
        nights=len(nights),
        mjd=[b.mjd.min(), b.mjd.max()],
        peaks=[min(y), max(y)],
        bright=int(sum(y <= -0.5)),
        all_bright=int((a.mag - a.groupby("oid").mag.transform("median") <= -0.5).sum()),
    )
    rng = np.random.default_rng(seed)
    for days in [1, 3, 10, 30]:
        starts = rng.uniform(0, t.max() - days, 20000)
        # Each injected one-mag event must brighten two different exposures by >=0.5.
        times = np.sort(t[y <= 0.5])
        hits = np.searchsorted(times, starts + days) - np.searchsorted(times, starts)
        report[f"hit_{days}d"] = np.mean(hits >= 2)
    w = 1 / (b.magerr.values**2 + 0.02**2)
    w /= w.sum()
    # Joint g,r sinusoid, one free baseline per ZTF object. Profile out intercepts once.
    masks = [b.oid.values == k for k in np.unique(b.oid)]

    def centered(x):
        z = x.copy()
        for m in masks:
            z[m] -= (w[m] @ x[m]) / w[m].sum()
        return z

    y = centered(y)
    df = 1 / (4 * t.max())
    start = int(np.ceil(1 / df))
    n = int(np.floor(144 / df)) + 1

    def tr(z, harm=1):
        s, c = trig_sum(t, z, df, n, freq_factor=harm, oversampling=5, Mfft=12)
        return s[start:], c[start:]

    s2, c2 = tr(w, 2)
    ss, cc, sc = (1 - c2) / 2, (1 + c2) / 2, s2 / 2
    for m in masks:
        sw, cw = tr(m * w)
        norm = w[m].sum()
        ss -= sw**2 / norm
        cc -= cw**2 / norm
        sc -= sw * cw / norm
    det = ss * cc - sc**2

    def scan(res):
        s, c = tr(w * res)
        gain = (cc * s * s + ss * c * c - 2 * sc * s * c) / det
        i = np.argmax(gain)
        return gain[i] / (w @ res**2), (start + i) * df

    power, freq = scan(y)
    theta = 2 * np.pi * freq * t
    A = np.stack([centered(np.sin(theta)), centered(np.cos(theta))], axis=1)
    coef = np.linalg.solve((A.T * w) @ A, A.T @ (w * y))
    direct = (w @ (A @ coef) ** 2) / (w @ y**2)
    assert abs(direct - power) < 1e-5
    null = []
    for _ in range(repeats):
        signs = rng.choice([-1.0, 1.0], size=len(nights))
        null.append(scan(centered(signs[idx] * y))[0])
    report.update(
        seed=seed,
        trials=n - start,
        grid_per_day=df,
        power=power,
        direct=direct,
        frequency_per_day=freq,
        semiamplitude=np.linalg.norm(coef),
        night_flips=repeats,
        above=int(sum(null >= power)),
        q95=np.percentile(null, 95),
    )
    return report


if __name__ == "__main__":
    report = optical()
    (P / "ztf.json").write_text(json.dumps(report, default=lambda v: v.tolist()))
    print(report)
