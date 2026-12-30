"""Opposite arcs measure an expansion without assigning every dipole to the wind."""

from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d, map_coordinates, gaussian_filter
from scipy.spatial import cKDTree
import pandas as pd

ROOT = Path(__file__).resolve().parent
BANDS = [(6.0, 8.0), (8.0, 12.0), (12.0, 16.0), (16.0, 20.0)]
PA = np.arange(5.0, 360, 10)
DIR = np.abs((PA - 15 + 90) % 180 - 90)
R = np.arange(4, 21.01, 0.02)
EPOCH = {"02": 52563.057, "16": 57676.1227}
EPOCH.update(
    {
        "14": 56917.338594,
        "24": 60671.087245,
        "09": 55048.339961,
        "hr": 52618.860717,
        "short": 55048.337484,
    }
)
ORIGIN = np.array([-1.9, -4.05])
PM = np.array([13.0, 5.8])


def epoch(k):
    return (EPOCH[k] - EPOCH["02"]) / 365.25


def prep(k, pm=PM, origin=ORIGIN, analyzer=None, mask=True, dilate=False):
    from register import C, FAMILIES, refs
    import warnings

    arrays = np.stack([np.load(C / (s + ".npy")) for s in FAMILIES[k]])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        im = np.nanmean(arrays, axis=0) if analyzer is None else arrays[analyzer]
    if not mask:
        return im, origin + 0.001 * pm * epoch(k)
    d = refs()
    d = d[d.r < 28]
    t = (EPOCH[k] - 57388.5) / 365.25
    xs, ys = (d[["x", "y"]].values + 0.001 * t * d[["pmra", "pmdec"]].values).T
    for x, y, g in zip(xs, ys, d.phot_g_mean_mag):
        u, v = int(round(630 + x / 0.04)), int(round(630 + y / 0.04))
        n = int(max(10, min(28, 10 + 3 * (18 - g))))
        if u + n < 0 or v + n < 0 or u - n >= 1261 or v - n >= 1261:
            continue
        im[max(v - n, 0) : v + n + 1, max(u - n, 0) : u + n + 1] = np.nan
    if dilate:
        from scipy.ndimage import binary_dilation

        im[binary_dilation(~np.isfinite(im), iterations=5)] = np.nan
    return im, origin + 0.001 * pm * epoch(k)


def profile(im, center):
    pa = np.deg2rad(np.arange(0.125, 360, 0.25))
    x = center[0] + np.sin(pa[:, None]) * R
    y = center[1] + np.cos(pa[:, None]) * R
    uv = np.array([630 + y / 0.04, 630 + x / 0.04])
    # Average intensities on individual rays after masking Gaia stars.
    valid = np.isfinite(im)
    z = map_coordinates(
        np.where(valid, im, 0.0), uv, order=3, mode="constant", cval=np.nan
    )
    wt = map_coordinates(valid.astype(float), uv, order=1, mode="constant")
    z[wt < 0.999] = np.nan
    return z.reshape(len(PA), -1, len(R))


def texture(z, s=0.065, broad=0.34):
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        v = np.nanmedian(z, axis=1)
    ok = np.isfinite(v)
    for j in range(len(v)):
        if ok[j].any():
            v[j] = np.interp(R, R[ok[j]], v[j, ok[j]])
    sm = lambda x: gaussian_filter1d(v, x / 0.02, axis=-1)
    return sm(s) - sm(broad)


def score(a, b, lo, hi):
    keep = (R >= lo) & (R < hi)
    # One shift per independent sector, normalizing away local brightness.
    shift = np.arange(-20, 21)
    i = np.where(keep)[0]
    x = a[:, i]
    y = b[:, i[:, None] + shift]
    x = x - x.mean(axis=1, keepdims=True)
    y = y - y.mean(axis=1, keepdims=True)
    norm = lambda t: np.sqrt(np.sum(t * t, axis=1))
    s = np.einsum("ij,ijk->ik", x, y) / (norm(x)[:, None] * norm(y))
    j = np.argmax(s, axis=1)
    r = np.arange(len(x))
    d = np.clip(j, 1, len(shift) - 2)
    u, v, w = s[r, d - 1], s[r, d], s[r, d + 1]
    dd = 0.5 * (u - w) / (u - 2 * v + w)
    dx = (shift[j] + np.where(j == d, dd, 0)) * 20
    return dx, s[r, j], s


def cells(a, b, dt, **kw):
    z = texture(a, **kw)
    y = texture(b, **kw)
    dif = texture(a[:, ::2], **kw) - texture(a[:, 1::2], **kw)
    frames = []
    for low, high in BANDS:
        r = (R >= low) & (R < high)
        q = 2 * z[:, r].std(axis=1) / dif[:, r].std(axis=1)
        dx, s, corr = score(z, y, low, high)
        cov = np.minimum(*[np.isfinite(x[:, :, r]).mean(axis=(1, 2)) for x in (a, b)])
        frames.append(
            pd.DataFrame(
                dict(low=low, pa=PA, off=DIR, speed=dx / dt, q=q, cov=cov, cc=s)
            )
        )
    return pd.concat(frames, ignore_index=True)


def opposed(tab):
    p = tab[tab.pa < 180].copy().reset_index(drop=True)
    q = tab[tab.pa >= 180].copy().reset_index(drop=True)
    assert (q.pa == p.pa + 180).all()
    p["dipole"] = (p.speed - q.speed) / 2
    p["speed"] = (p.speed + q.speed) / 2
    for name in ["q", "cov", "cc"]:
        p[name] = np.minimum(p[name], q[name])
    p["valid"] = (p.q >= 3) & (p["cov"] >= 0.8)
    p["zone"] = np.select([p.off <= 20, p.off >= 60], ["beam", "waist"], "middle")
    return p


def trans(p):
    s = p[(p.low >= 8) & p.valid]
    m = np.deg2rad(s.pa)
    xy = np.c_[np.sin(m), np.cos(m)]
    v = s.dipole.values
    # Least absolute deviations via smooth 1 mas/year loss, symmetric on opposed rays.
    from scipy.optimize import least_squares

    return least_squares(lambda x: xy @ x - v, [0.0, 0.0], loss="soft_l1").x
