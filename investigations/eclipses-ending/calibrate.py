"""Historical dataset benchmark. The period finder sees times and fluxes only."""

from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter
from obtain import keys, path, POS, CACHE


def kepler(k):
    chunks = []
    for key in keys("early"):
        if key[:2] != (k, "K") or not path(key).exists():
            continue
        with fits.open(path(key)) as h:
            tab = h[1].data
            t = tab["TIME"] + h[1].header["BJDREFI"] - 2400000
            f = tab["PDCSAP_FLUX"].astype(float)
            sap = tab["SAP_FLUX"].astype(float)
            use = np.isfinite(f + t + sap) & (f > 0) & (tab["SAP_QUALITY"] == 0)
            f = f[use]
            # Median baseline of ~2.5 days, used only to find the period.
            chunks.append(
                np.c_[
                    t[use],
                    f / median_filter(f, size=121) - 1,
                    f / np.median(f),
                    sap[use] / np.median(sap[use]),
                    np.full(len(f), key[2]),
                ]
            )
    return np.concatenate(chunks)


def blind(t, f):
    # Give excursions deeper than the positive tail equal weight to resist glitches.
    scale = np.percentile(f, 99.5) - np.median(f)
    b = BoxLeastSquares(t, np.clip(f - np.median(f), -6 * scale, 3 * scale))
    freq = np.arange(1 / 55, 1 / 2, 0.000005)
    fit = b.power(1 / freq, [0.08, 0.16, 0.32, 0.56], oversample=5)
    p = fit.power.copy()
    out = []
    for _ in range(5):
        i = np.argmax(p)
        out.append(
            [
                fit.period[i],
                fit.transit_time[i],
                fit.duration[i],
                fit.depth[i],
                p[i] / fit.power.max(),
            ]
        )
        p[abs(freq - freq[i]) < 0.5 / np.ptp(t)] = 0
    return np.array(out)


def clock(raw, orbit, epoch):
    """Linear centre correction from Kepler. Never alter predicted geometry."""
    t, y = raw[:, :2].T
    points = []
    for center, j, impact, depth, w in orbit:
        if center > t[-1]:
            break
        if depth < 2 or center < t[0]:
            continue
        mask = abs(t - center) < 0.8
        if mask.sum() < 48:
            continue
        x = (t[mask] - center) * 24
        f = -y[mask] * 1000
        peak = f.argmax()
        if f[peak] < max(0.3 * depth, 1):
            continue
        core = (abs(x - x[peak]) < max(w * 0.90, 2)) & (f > 0.08 * f[peak])
        if sum(core) < 3 or max(np.diff(x[core])) > 0.8:
            continue
        dt = np.average(x[core], weights=f[core])
        points.append((center, j, dt, f[peak], sum(core)))
    a = np.array(points)
    z = (a[:, 0] - epoch) / 365.25
    ok = np.ones(len(a), bool)
    for _ in range(5):
        coef = np.polyfit(z[ok], a[ok, 2], 1)
        r = a[:, 2] - np.polyval(coef, z)
        ok = abs(r) < max(0.3, 6 * np.median(abs(r)))
    return coef, np.c_[a, ok, r]


def shift(t, k, coef):
    from dynamics import SYSTEMS

    return np.polyval(coef, (t - SYSTEMS[k][0]) / 365.25) / 24


if __name__ == "__main__":
    for k in POS:
        raw = kepler(k)
        result = blind(*raw[:, :2].T)
        print(k, len(raw), result.round(5), flush=True)
        np.save(CACHE / f"bls{k}", result)
