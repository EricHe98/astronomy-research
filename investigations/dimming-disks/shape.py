"""Geometry and photometry of a dimming point source against extended light."""

import numpy as np
import pandas as pd

P = [f"p{i}" for i in range(18)]


def mtf(p):
    f = np.fft.rfft(p, axis=-1)
    return -np.log(np.maximum(1e-9, np.abs(f[..., 2] / f[..., 0])))


def design(d):
    row = d["row"].values
    field = d.fov.values
    strip = d.strip.values
    chip = field * 1000 + row * 10 + strip
    gate = d.gate.values.astype(int)
    m = d.mag.values
    c = d.color.values
    nu = 1.76 - 1.61 / np.pi * np.arctan(0.531 * np.clip(c, 0.5, 4))
    t = d.mjd.values
    yr = np.searchsorted([57050, 57500, 58050, 58300], t)
    tm = ((t - 56800) // 40).astype(int)
    out = []

    def term(code, pen, scale=1):
        out.append((np.unique(code, return_inverse=True)[1].ravel(), pen, scale))

    term(np.ones(len(d)), 0.01)
    term(np.ones(len(d)), 0.05, (nu - 1.4) * 5)
    term(np.ones(len(d)), 0.1, (nu - 1.4) ** 2 * 25)
    term(chip, 2)
    term(gate, 7)
    term(d.cls.values, 10)
    term(np.rint(2 * m), 15)
    term(field * 100 + tm, 8)
    term(chip * 10 + yr, 5)
    term(chip * 100 + gate, 12)
    term(chip, 15, (nu - 1.4) * 5)
    term(chip * 100 + tm, 6)
    term(field * 1000000 + np.floor(t * 4).astype(int), 4)
    term(field * 1000000 + row * 100000 + np.floor(t / 2).astype(int), 5)
    return out


def learn(A, y, mask, loops=16):
    # Cyclic ridge updates. Never estimate coefficients from a target.
    w = mask.astype(float)
    r = y.copy()
    coeff = [0.0] * len(A)
    for i in range(loops):
        if i in (3, 8, 12):
            w = mask * np.minimum(1, 0.025 / np.maximum(1e-7, abs(r)))
        for j, (k, l, f) in enumerate(A):
            r += coeff[j]
            b = np.bincount(k, w * f * r) / (np.bincount(k, w * f * f) + l)
            coeff[j] = b[k] * f
            r -= coeff[j]
    return y - r


def calibrate(s, p, controls, loo=False, harmonic=2):
    sc = s[s.n >= 3].copy().sort_values(["sid", "mjd"]).reset_index(drop=True)
    sc["color"] = sc.color.fillna(sc.groupby("sid").color.transform("median"))
    z = p.merge(sc.rename_axis("scan").reset_index(), on="tid", validate="many_to_one")
    assert z.color.notna().all() and np.isfinite(z[P].to_numpy()).all()
    A = design(z)
    profiles = z[P].to_numpy()
    y = (
        mtf(profiles)
        if harmonic == 2
        else -np.log(np.maximum(1e-7, abs(np.fft.rfft(profiles)[:, harmonic])))
    )
    use = z.sid.isin(controls).values
    model = learn(A, y, use)
    if loo:
        for sid, idx in z[use].groupby("sid").groups.items():
            train = use.copy()
            train[idx] = False
            model[idx] = learn(A, y, train)[idx]
    z["model"] = model
    z["obs"] = y
    z["dy"] = y - model
    rg = z.groupby("scan")
    sc["res"] = rg.dy.median()
    sc["raw"] = rg.obs.median()
    sc["gate"] = rg.gate.median()
    sc["scatter"] = rg.dy.std()
    return sc, z


def runs(x):
    return np.r_[0, np.cumsum(np.diff(x.mjd) > 1)]


def direction(z):
    return np.degrees(np.arctan2(z[1], z[0])) % 360


def broadening(x):
    a = np.radians(x.pa.values) * 2
    b = np.linalg.lstsq(
        np.c_[np.ones(len(a)), np.cos(a), np.sin(a)], x.res.values, rcond=None
    )[0]
    return direction(b[1:]) / 2, np.linalg.norm(b[1:]), b[0]


def inverse(x, m0):
    return 10 ** (0.4 * (x.mag.values - m0)) - 1


def track(x, acc=True, field=False, chrom=True):
    phase = np.deg2rad(x.pa.values)
    sky = np.c_[np.cos(phase), np.sin(phase)]
    time = (x.mjd.values - 57936.375) / 365.25
    A = np.c_[sky, sky * time[:, None], x.plx]
    if acc:
        A = np.c_[A, sky * (time[:, None] ** 2)]
    if chrom:
        col = x.color.fillna(x.color.median()).values
        delta = (
            1.76 - 1.61 / np.pi * np.arctan(0.531 * col) - x.nu.values
        ) * x.cf.values
        A = np.c_[A, delta]
    if field:
        A = np.c_[A, x.fov, np.sin(2 * phase), np.cos(2 * phase)]
    m0 = np.percentile(x.mag, 10)
    u = inverse(x, m0)
    H = np.c_[A, sky * u[:, None]]
    e = np.hypot(0.2, x.err.values)
    coef = np.linalg.lstsq(H / e[:, None], x.al.values / e, rcond=None)[0]
    v = coef[-2:]
    return direction(v), np.linalg.norm(v), x.al.values - A @ coef[:-2], v
