"""Transfer modern empirical spectra to actual IUE sampling and control backgrounds."""

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from ratio import FE, central, compute, data, logs, moments, rebin, reliable, scans


def controls(d, s):
    out = []
    for key in ("tau", "gcru"):
        ok = (d["sample"] == key) & (d.aperture == "LARGE") & reliable(d)
        for aligned in [False, True]:
            y = logs(d, s, velocity=aligned)[:, FE]
            sel = ok & (np.isfinite(y).sum(axis=1) >= 2)
            q = d.loc[sel, ["day", "season", "window"]].copy()
            q["v"] = np.nanmean(y[sel], axis=1)
            n = q.groupby("day").mean()
            contrast = n.v[n.window > 0].mean() - n.v[n.window < 0].mean()
            out.append([key, aligned, len(q), len(n), n.v.std(), contrast])
    return pd.DataFrame(
        out, columns=["star", "aligned", "frames", "days", "scatter", "high_minus_low"]
    )


def inject(d, s, reps=256):
    rng = np.random.default_rng(198711)
    m, x, profiles = scans(d, s)
    sample = d["sample"].isin(["tau", "gcru"])
    scale = compute(s)[2][:, FE]
    ix = d.index[sample & (d.exposure < 400) & (np.median(scale, axis=1) < 3)]
    # Whole weak spectra retain real background correlations, flags and read noise.
    # Fixed exposure shifts are removed as in the analysis. Leave a residual alignment
    # error, the same for all seven lines, plus a random width change.
    blank = s[ix]
    ref = np.stack(
        [gaussian_filter1d(profiles, q / 2.0, axis=2) for q in [8.0, 10.0, 12.0]]
    )
    assert len(blank) > 10
    g, ideal = rebin(d, s)
    truth = moments(g, ideal).log_diff.to_numpy()[FE].mean()
    results = []
    for strength in [3.0, 6.0, 12.0]:
        for frac in [0.0, 0.5, 1.0]:
            for win in [1, -1]:
                selected = m.index[m.window == win]
                j = rng.choice(selected, reps)
                u = blank[rng.integers(len(blank), size=reps)].copy()
                z = rng.integers(3, size=reps)
                jitter = rng.normal(0, 3.0, reps)
                width = rng.uniform(0.90, 1.1, reps)
                base = np.mean(ref, axis=1)
                for k in range(reps):
                    for l in FE:
                        wave, f, e, _dq = u[k, l]
                        v = wave[np.isfinite(wave)]
                        if not len(v):
                            continue
                        signal = ref[z[k], j[k], l]
                        norm = base[z[k], l]
                        target = frac * signal / np.max(signal) + (
                            1 - frac
                        ) * norm / np.max(norm)
                        t = (v - jitter[k]) / width[k]
                        sp = np.interp(t, x, target)
                        noise = (
                            np.median(e[(e > 0) & np.isfinite(e)])
                            if np.any(e > 0)
                            else 0
                        )
                        f[: len(v)] += sp * strength * noise
                y = compute(u)[0][:, FE]
                ok = np.isfinite(y).sum(axis=1) >= 2
                results.append(
                    [
                        strength,
                        frac,
                        win,
                        int(ok.sum()),
                        np.nanmean(np.nanmean(y[ok], axis=1)),
                        np.std(np.nanmean(y[ok], axis=1)),
                    ]
                )
    q = pd.DataFrame(
        results, columns=["peak", "fraction", "side", "kept", "mean", "sigma"]
    )
    print("ideal", truth, "blank", len(blank))
    a = q[q.side == 1].reset_index(drop=True)
    b = q[q.side == -1].reset_index(drop=True)
    return a[["peak", "fraction"]].assign(
        kept=a.kept + b.kept,
        high_minus_low=a["mean"] - b["mean"],
        scatter=np.hypot(a.sigma, b.sigma) / np.sqrt(2),
    )


def calibration(d, s):
    c = central(d)
    peak = compute(s[c])[1]
    print("peak recovery", moments(d[c], peak))
    for dv in [False, True]:
        for sigma in [0.0, 10.0]:
            u = logs(d[c], s[c], dv, blur=sigma)
            print("centre", dv, sigma, moments(d[c], u).log_diff.round(3).tolist())
    a, y = rebin(d, s)
    print("complete slits", len(a), moments(a, y))
    print(controls(d, s))
    print(inject(d, s))


if __name__ == "__main__":
    import sys

    from obtain import C

    calibration(*data(C / "cal" if "--calibrate" in sys.argv else "spectra"))
