"""Reduce Gaia epoch CCD data to sky and brightness measurements per crossing."""

import numpy as np


def vector(x):
    return np.asarray(str(x).strip("()").split(","), float)


T0 = 57936.875


def reduce(g, p):
    assert g.source_id.nunique() == 1 and g.transit_id.is_unique
    p = p[p.source_id == g.source_id.iloc[0]].set_index("transit_id")
    assert p.index.is_unique
    rows = []
    for row in g.itertuples():
        t = (vector(row.obs_time_tcb) + row.obs_time_bary_corr) / 86400e9 + 55197.5
        y = vector(row.centroid_pos_al)
        e = vector(row.centroid_pos_error_al)
        a = vector(row.scan_pos_angle)
        c = vector(row.colour_factor_al)
        gate = vector(row.gates)
        agis = np.array([v.strip() == "true" for v in row.used_by_agis_al.strip("()").split(",")])
        good = np.isfinite(t + y + e + a + c + row.parallax_factor_al) & (e > 0)
        good[0] = False

        def agg(keep):
            if keep.sum() < 3:
                return [np.nan, np.nan, np.nan, keep.sum()]
            m = np.median(y[keep])
            scale = max(np.median(e[keep]), 1.4826 * np.median(abs(y[keep] - m)))
            return [m, 1.2533 * scale / np.sqrt(keep.sum()), np.median(c[keep]), keep.sum()]

        if not np.any(np.isfinite(t)):
            continue
        mag = col = rp = sn = np.nan
        if row.transit_id in p.index:
            f = p.loc[row.transit_id]
            if f.g_n_obs >= 3 and f.g_flux_over_error >= 10:
                mag = f.g_mag
                sn = f.g_flux_over_error
            if f.bp_flux_over_error > 5 and f.rp_flux_over_error > 5:
                col = f.bp_mag - f.rp_mag
            if f.rp_flux_over_error > 5:
                rp = f.rp_mag
        rows.append(
            [
                np.nanmedian(t),
                np.nanmedian(a),
                row.parallax_factor_al,
                *agg(good),
                *agg(good & agis),
                mag,
                col,
                rp,
                sn,
                row.nu_eff_used_in_astrometry,
                np.nanmedian(gate),
                ((int(row.transit_id) >> 15) & 3),
                int(row.blended),
                int(row.multipeak),
            ]
        )
    return np.round(np.array(sorted(rows)).reshape(-1, 20), 8)


def combine(z, accepted=False, floor=0.15):
    if len(z) == 0:
        return np.empty((0, 20))
    a = z.copy()
    if accepted:
        a[:, 3:7] = a[:, 7:11]
    out = []
    for h in np.split(a, np.flatnonzero(np.diff(a[:, 0]) > 1 / 1440) + 1):
        q = h[np.isfinite(h[:, 3])]
        f = h[np.isfinite(h[:, 11])]
        if len(q) == 0 or len(f) == 0:
            continue
        m = q[0].copy()
        m[3] = np.mean(q[:, 3])
        m[4] = np.hypot(max(q[:, 4]), floor)
        m[5] = np.mean(q[:, 5])
        m[11:15] = f[np.argmax(f[:, 14]), 11:15]
        m[18:20] = h[:, 18:20].max(0)
        out.append(m)
    return np.asarray(out).reshape(-1, 20)


def colour(x):
    mag = x[:, 11]
    c = x[:, 12]
    good = np.isfinite(c) & (c > -1) & (c < 6)
    if good.sum() < 4:
        return np.zeros(len(c))
    dist = abs(mag[:, None] - mag[good])
    shape = np.median(c[good][np.argsort(dist, axis=1)[:, :5]], axis=1)
    return 1.76 - 1.61 / np.pi * np.arctan(0.531 * shape) - x[:, 15]


def system(x, acc=True, chrom=True, field=False):
    t = (x[:, 0] - T0) / 365.25
    a = np.deg2rad(x[:, 1])
    sky = np.c_[np.cos(a), np.sin(a)]
    base = np.c_[sky, sky * t[:, None], x[:, 2]]
    if acc:
        base = np.c_[base, sky * t[:, None] ** 2]
    delta = x[:, 5] * colour(x)
    y = x[:, 3] + delta
    if chrom:
        base = np.c_[base, delta]
    if field:
        base = np.c_[base, x[:, 17], np.sin(2 * a), np.cos(2 * a)]
    return base, sky, y


def fit(x, signal, **kwargs):
    base, sky, y = system(x, **kwargs)
    s = x[:, 4]
    H = base / s[:, None]
    R = np.c_[y, sky * signal[:, None]] / s[:, None]
    R -= H @ (np.linalg.pinv(H) @ R)
    r, Z = R[:, 0], R[:, 1:]
    b = np.linalg.lstsq(Z, r, rcond=None)[0]
    e = r - Z @ b
    return b, r @ r - e @ e, e @ e, np.linalg.cond(Z), e, r, Z


def binary(x, **kwargs):
    u = 10 ** (0.4 * (x[:, 11] - np.percentile(x[:, 11], 10))) - 1
    b, g, c, k, e, r, Z = fit(x, u, **kwargs)
    return np.r_[
        len(x), b, np.linalg.norm(b), np.degrees(np.arctan2(*b[::-1])) % 360, g, g / (g + c), k, c
    ]


def visits(t):
    return np.cumsum(np.r_[0, np.diff(t) > 1.0])


def flip(x, signal, n=8192, seed=2847, **kwargs):
    # Cluster sign changes of null residuals. Keep each time, scan,
    # brightness, colour and field fixed. Refit plate on every trial.
    b, g, c, k, e, r, Z = fit(x, signal, **kwargs)
    q = np.linalg.qr(Z)[0]
    label = visits(x[:, 0])
    w = np.zeros((label.max() + 1, 2))
    np.add.at(w, label, q * r[:, None])
    rng = np.random.default_rng(seed)
    samples = rng.choice([-1.0, 1.0], size=(n, len(w))) @ w
    scores = np.sum(samples**2, axis=1)
    return np.r_[g, g / (c + g), sum(scores >= g - 1.0e-8), np.quantile(scores, 0.99), len(w)]


def evaluate(x):
    u = 10 ** (0.4 * (x[:, 11] - np.percentile(x[:, 11], 10))) - 1

    def direction(y):
        H, sky, _ = system(y)
        signal = 10 ** (0.4 * (y[:, 11] - np.percentile(y[:, 11], 10))) - 1
        # Each half needs two identifiable sky components and residual degrees of freedom.
        rank = np.linalg.matrix_rank(H)
        if len(y) <= rank + 2 or np.linalg.matrix_rank(np.c_[H, sky * signal[:, None]]) < rank + 2:
            return np.nan
        return binary(y)[4]

    return np.r_[binary(x), flip(x, u)[2:], *[direction(y) for y in np.array_split(x, 2)]]
