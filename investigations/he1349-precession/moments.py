"""Triplet first moments with a shared continuum and explicit error propagation."""

import numpy as np
from scipy.optimize import curve_fit

CA = np.array([8498.02, 8542.09, 8662.14])
C = 299792.458


def mad(a):
    return 1.4826 * np.median(abs(a - np.median(a)))


def continuum(w, f, e, ok, ca, degree):
    x = (w - ca[1]) / 180
    X = np.vander(x, degree + 1, increasing=True)
    side = ok & (np.min(abs(w[:, None] / ca - 1), axis=1) * C > 1050)
    side &= abs(w - ca[1] + 96) > 22
    # Estimate broad continuum from clean sidebands. Clip only sidebands.
    keep = side
    for j in range(4):
        A = X[keep] / e[keep, None]
        cov = np.linalg.inv(A.T @ A)
        b = cov @ (A.T @ (f[keep] / e[keep]))
        y = X @ b
        r = (f - y) / e
        inflate = max(1.0, mad(r[keep]))
        if j != 3:
            keep = side & (np.abs(r) < 4 * inflate)
    return y, X, cov, inflate, mad((f / y - 1)[keep])


def measure(a, bc, width=850, degree=2, strict=False, shift=0.0, profile=False):
    ca = CA + shift
    w, f, e, q = a
    m = (w >= 8380 + shift) & (w <= 8780 + shift)
    w, f, e, q = [z[m] for z in a]
    w = w * (1 + bc / C)
    v = (w[None, :] / ca[:, None] - 1) * C
    # The default ESO pipeline tolerates interpolated-flag codes 20-22.
    ok = (
        np.isfinite(e + f)
        & (e > 0)
        & ((q.astype(int) & (2147483647 if strict else 2140143615)) == 0)
    )
    ok &= e < np.median(e[ok]) * 3.0
    e = np.where(ok, e, 1.0)
    f = np.where(ok, f, 0.0)
    y, X, cov, inflation, rms = continuum(w, f, e, ok, ca, degree)
    if np.min(y) <= 0:
        return None
    # Integrate on exact pixel widths, splitting the overlap at the
    # nearest line. Interpolate isolated missing sky/quality samples.
    mask = (np.abs(v) < width) & (np.argmin(abs(v), axis=0) == np.arange(3)[:, None])
    gaps = np.array([np.mean(~ok[k]) for k in mask])
    if max(gaps) > 0.3:
        return None
    ew = mask * np.gradient(w)
    W = np.vstack([ew, ew * v, ew * np.sign(v)])
    good = np.flatnonzero(ok)
    for j in np.flatnonzero(~ok & mask.any(axis=0)):
        ix = good.searchsorted(j)
        l, r = good[ix - 1], good[ix]
        W[:, l] += W[:, j] * (w[r] - w[j]) / (w[r] - w[l])
        W[:, r] += W[:, j] * (w[j] - w[l]) / (w[r] - w[l])
        W[:, j] = 0.0
    excess = f / y - 1
    values = W @ excess
    area, num, wing = np.split(values, 3)
    # Excess = F / C - 1. Continuum pixels are disjoint from all lines.
    H = W * (e / y)
    D = -(W * (f / y**2)) @ X
    V = (H @ H.T + D @ cov @ D.T) * inflation**2
    total = area.sum()
    se = V[:3, :3].sum() ** 0.5
    vel = num.sum() / total
    dv = np.r_[[-vel] * 3, np.ones(3), np.zeros(3)] / total
    err = np.sqrt(dv @ V @ dv)
    per = num / area
    # Dennihy et al. actually use the half-integrated equivalent width,
    # not the flux-weighted mean. Preserve both observables.
    integral = np.cumsum(W[:3] * excess, axis=1)
    half = []
    for j in range(3):
        if area[j] <= 0:
            half.append(np.nan)
            continue
        ix = np.flatnonzero(integral[j] >= area[j] / 2)[0]
        if ix == 0:
            step = v[j, 1] - v[j, 0]
            half.append(v[j, 0] + step * (area[j] / (2 * integral[j, 0]) - 0.5))
            continue
        step = v[j, ix] - v[j, ix - 1]
        half.append(
            v[j, ix]
            + step
            * ((area[j] / 2 - integral[j, ix - 1]) / (integral[j, ix] - integral[j, ix - 1]) - 0.5)
        )
    half = np.array(half)
    if profile:
        return (w, excess, ok, e / y, ca, mask, y, (inflation, cov, X, e, f, y, W, ok))
    return dict(
        half=half,
        median_v=np.nanmean(half) if np.any(area > 0) else np.nan,
        area=area,
        area_err=np.sqrt(np.diag(V))[:3],
        velocities=per,
        sum=total,
        se=se,
        v=vel,
        formal=err,
        wing=wing.sum() / total,
        z=total / se,
        scatter=mad(per),
        missing=gaps,
        rms=rms,
        passed=bool(total > 4 * se and sum(area > 0) >= 2),
    )


def halpha(a, bc):
    w, f, e, q = a
    v = (w / 6562.80 - 1) * C + bc
    m = (abs(v) < 960) & np.isfinite(f + e) & (e > 0)
    if m.sum() < 40:
        return None
    x = v[m]
    y = f[m] / np.median(f[m])

    def model(x, a, b, d, mu, width):
        return a + b * x / 1000 - d * np.exp(-0.5 * ((x - mu) / width) ** 2)

    try:
        opt, cov = curve_fit(
            model,
            x,
            y,
            p0=[1, 0, 0.12, 20, 100],
            bounds=([0.6, -1, 0, -230, 20], [1.4, 1, 1, 230, 440]),
        )
        return [opt[3], np.sqrt(cov[3, 3])]
    except RuntimeError:
        return None


def halferr(a, bc, seed):
    w, y, ok, e, ca, mask, base, bundle = measure(a, bc, profile=True)
    inflate, cov, X, err, f, cont, W, valid = bundle
    # Transfer measured positive adjacent-pixel covariance to the draws.
    side = (
        (np.min(abs(w[:, None] / CA - 1), axis=1) * C > 1050)
        & ok
        & (abs(w - 8446) > 22)
        & (abs(y) < 4 * e * inflate)
    )
    both = side[:-1] & side[1:]
    z = y / e
    rho = np.clip(np.corrcoef(z[:-1][both], z[1:][both])[0, 1], 0, 0.85)
    rng = np.random.default_rng(seed)
    n = 384
    # Stationary AR(1), with the same long-run variance allowance for the
    # sideband fit. Sample each actual quotient, including profile flux.
    from scipy.signal import lfilter

    noise = lfilter([np.sqrt(1 - rho * rho)], [1, -rho], rng.normal(size=(n, len(y))), axis=1)
    coeff = rng.multivariate_normal(np.zeros(len(cov)), cov, n)
    continuum = cont + inflate * np.sqrt((1 + rho) / (1 - rho)) * (coeff @ X.T)
    q = (f + noise * inflate * err) / continuum - 1
    half = []
    for k in range(3):
        m = W[k] > 0
        v = (w[m] / CA[k] - 1) * C
        cs = np.cumsum(q[:, m] * W[k, m], axis=1)
        half.append(v[(cs >= 0.5 * cs[:, [-1]]).argmax(axis=1)])
    p = np.mean(half, axis=0)
    return np.diff(np.percentile(p, [16, 84]))[0] / 2, rho


def assess(h, a):
    bc = h["bc"]
    u = measure(a, bc)
    out = dict(**h, ha=halpha(a, bc), passed=False)
    if u is None:
        out["reason"] = "invalid continuum or <70% unmasked"
        return out
    out.update({k: u[k] for k in ("z", "sum", "se", "area", "area_err", "rms", "missing")})
    if not u["passed"]:
        out["reason"] = "weak triplet"
        return out
    out["passed"] = True
    out.update({k: u[k] for k in ("median_v", "half", "v", "formal", "wing", "velocities")})
    err, rho = halferr(a, bc, int(h["mjd"] * 1000))
    alt = {}
    for key, kw in [
        ("700", dict(width=700)),
        ("1000", dict(width=1000)),
        ("linear", dict(degree=1)),
        ("cubic", dict(degree=3)),
        ("strict", dict(strict=True)),
    ]:
        s = measure(a, bc, **kw)
        alt[key] = None if s is None or not s["passed"] else [s["median_v"], s["v"]]
    scatter = np.nanstd(u["half"], ddof=1) / np.sqrt(np.isfinite(u["half"]).sum())
    maxshift = max([0.0] + [abs(x[0] - u["median_v"]) for x in alt.values() if x is not None])
    out.update(
        noise=err,
        rho=rho,
        line_scatter=scatter,
        shift=maxshift,
        alt=alt,
        sigma=np.hypot(10, max(err, scatter, maxshift, 30.0)),
    )
    return out
