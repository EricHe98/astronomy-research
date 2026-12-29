"""Models in mas/yr. A rate of 1 per kyr times 1 arcsec gives 1 mas/yr."""

import numpy as np
import pandas as pd

from track import info, measure, motion

T1 = (56392.06 - 52927.89) / 365.25
T2 = (60914.90 - 56392.06) / 365.25
TP = (56790.1 - 49902.3) / 365.25
# west, north arcsec offsets relative to Banovetz et al. Table 2
COS = 15 * np.cos(np.deg2rad(72 + 113.92 / 3600))
SITES = {
    "Banovetz": (0.0, 0.0),
    "Finkelstein": (0.43 * COS, -0.98),
    "X-forward": (0.516 * COS, 0.45),
    "X-reverse": (0.432 * COS, 1.17),
    "compact": (-0.22 * COS, -6.28),
}


def table(p, a, b, dt, offset=None, **kw):
    z = measure(a, b, offset, **kw)
    d = motion(pd.concat([info(p), z], axis=1), dt)
    d["u"] = 50 * d.dx / dt
    d["v"] = 50 * d.dy / dt
    return d


def quality(d, rho=0.93):
    return (
        (d.rho >= rho)
        & (d[["dx", "dy"]].abs().max(axis=1) < 4.8)
        & (d.s1 / d.s0).between(0.50, 2.0)
    )


def vec(d):
    return d[["u", "v"]].values


def loc(d):
    return d[["x", "y"]].values * 0.05


def weights(d):
    return 1.0 / d.groupby("sector").x.transform("size").values


def fit(d, site=None, two=False):
    # Equal total weight per 20 degree sector, Huber on the two-vector length.
    x = loc(d)
    if site is not None:
        x = x - np.array(site)
    z = [x.ravel()]
    if two:
        z.append((x * d.slow.values[:, None]).ravel())
    if site is None:
        z.extend(np.tile(np.eye(2), (len(x), 1)).T)
    A = np.stack(z, axis=1)
    v = vec(d).ravel()
    base = weights(d)
    w = base
    for _ in range(14):
        B = A.T * np.repeat(w, 2)
        beta = np.linalg.solve(B @ A, B @ v)
        dev = np.linalg.norm((A @ beta - v).reshape(-1, 2), axis=1)
        w = base / np.maximum(1, dev / 1.25)
    if site is not None:
        beta = np.r_[beta, -beta[0] * np.asarray(site)]
    return np.insert(beta, 1, 0.0) if not two else beta


def center(b):
    return -b[2:] / b[0]


def pred(d, b):
    return loc(d) * (b[0] + b[1] * d.slow.values[:, None]) + b[2:]


def loss(d, b):
    z = np.linalg.norm(vec(d) - pred(d, b), axis=1)
    return np.where(z < 1.25, z * z, 2.50 * z - 1.25**2)


def ratecontrast(d):
    fast = d[~d.slow].groupby("sector").rate.median().mean()
    slow = d[d.slow].groupby("sector").rate.median().mean()
    return fast - slow


def summarize(d):
    b = fit(d)
    return np.r_[b[0], center(b), ratecontrast(d), -fit(d, two=True)[1]]


def jk(d, fun=summarize):
    stats = []
    for size in [20, 45]:
        k = d.pa // size
        vals = np.stack([fun(d[k != i]) for i in np.unique(k)])
        stats.append(vals.std(axis=0) * np.sqrt(len(vals) - 1))
    return fun(d), np.maximum(*stats)


def dilation(images, initial, cont, p):
    """Compare scaled images directly without identifying or matching any knot."""
    from scipy import ndimage as nd

    from track import R

    yy, xx = np.mgrid[-R : R + 1, -R : R + 1]
    radius = np.hypot(xx, yy)
    # Selection and masks use only 2003 light. Require finite coverage for all
    # trial dilations and smoothing kernels, the same on every comparison.
    light = nd.gaussian_filter(np.nan_to_num(initial), 1.1)
    stars = nd.gaussian_filter(np.nan_to_num(cont + 0.001), 1.1)
    veto = (stars > 0.026) | (nd.gaussian_filter(stars, 2.8) > 0.026)
    good = (radius > 120) & (radius < 440) & (light > 0.025)
    good &= nd.distance_transform_edt(~veto) >= 14
    good &= nd.distance_transform_edt(np.isfinite(images).all(axis=0)) > 22
    good &= np.isfinite(cont)
    distant = np.ones(light.shape, bool)
    distant[p[:, 1] + R, p[:, 0] + R] = False
    far = nd.distance_transform_edt(distant)[good] > 20
    color = (light > 6 * np.maximum(0.003, stars))[good]
    pts = np.array([yy[good], xx[good]])
    tags = ((np.degrees(np.arctan2(-pts[1], pts[0])) % 360) // 20).astype(int)
    # A minimum count gives spatial support, not a count of independent trials.
    sels = [color, color & far, far]

    def texture(img):
        v = np.nan_to_num(img)
        return nd.gaussian_filter(v, 1.1) - nd.gaussian_filter(v, 3)

    fields = [texture(x) for x in images]
    rates = np.r_[np.arange(-80, 81) / 100, 1000 / 1948, 1000 / 1738]
    fixed = [int(np.flatnonzero(rates == v)[0]) for v in (0.0, 0.33)]
    rows = []
    for first, last, dt in [(0, 1, T1), (1, 2, T2), (0, 2, T1 + T2)]:
        source = fields[first][good]
        coeff = nd.spline_filter(fields[last])
        # Each row stores the same angular pixels sampled at one trial radius.
        all_flux = np.array(
            [
                nd.map_coordinates(
                    coeff, R + pts * (1 + dt * q / 1000), order=3, prefilter=False
                )
                for q in rates
            ]
        )
        for label, mask in zip(
            ["line", "off-peak line", "off-peak no color"], sels, strict=True
        ):
            curves = []
            pixels = 0
            for i in range(18):
                keep = mask & (tags == i)
                if keep.sum() < 75:
                    continue
                pixels += keep.sum()
                x = source[keep]
                y = all_flux[:, keep]
                x = x - x.mean()
                y = y - y.mean(axis=1, keepdims=True)
                curves.append((y @ x) / (np.linalg.norm(y, axis=1) * np.linalg.norm(x)))
            corr = np.column_stack(curves)
            score = corr.mean(axis=1)
            ix = score.argmax()
            omitted = rates[(corr.sum(axis=1, keepdims=True) - corr).argmax(axis=0)]
            wins = (corr[fixed[1]] > corr[-2:]).sum(axis=1)
            row = [
                pixels,
                len(curves),
                rates[ix],
                omitted.min(),
                omitted.max(),
                *score[[*fixed, -2, -1]],
                *wins,
            ]
            print(
                "Global dilation",
                first,
                last,
                label,
                "pixels/sectors, best, leave-one range, correlations and wins",
                np.round(row, 4),
            )
            rows.append(row)
    return np.array(rows)


def examine(d, lab):
    stat, se = jk(d)
    v = fit(d)
    print(
        lab,
        len(d),
        d.sector.nunique(),
        "rate, pole, sector contrast, intercept-adjusted contrast",
        stat.round(4),
        "jk",
        se.round(4),
        "age",
        round(1000 / v[0]),
        "median speed",
        round(d.speed.median(), 3),
    )
    return stat, se


def forecasts(d):
    out = {"single": fit(d, (0, 0)), "two": fit(d, (0, 0), True), "free": fit(d)}
    out.update(
        {f"scale{t}": np.array([1000 / t, 0.0, 0.0, 0.0]) for t in [1738, 1948, 2600]}
    )
    return out


def compare(d, models):
    means = {}
    for name, b in models.items():
        v = loss(d, b)
        sector = pd.Series(v, index=d.index).groupby(d.sector).mean()
        means[name] = sector
    return pd.DataFrame(means)
