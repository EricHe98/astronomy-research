"""Single-event times from integrated two-star templates, with local depth and baseline."""

from functools import lru_cache
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.integrate import cumulative_trapezoid
from orbits import DAY, RS, STAR, geometry, state, ref


def blind(x):
    """Find repeated deep events without a period or eclipse phase."""
    t, y, _, _, _, quality, group, _ = x.T
    z = y.copy()
    for j in np.unique(group):
        z[group == j] /= np.nanmedian(y[group == j])
    lows = np.flatnonzero((quality == 0) & (z < 0.90))
    return find_period(t[lows], z[lows])


def find_period(t, z):
    groups = np.split(np.arange(len(t)), np.where(np.diff(t) > 0.25)[0] + 1)
    mid = np.array([np.average(t[g], weights=1 - z[g]) for g in groups if len(g) >= 3])
    dt = (mid[:, None] - mid[None, :]).ravel()
    dt = np.sort(dt[(dt > 3) & (dt < 80)])
    support = np.searchsorted(dt, dt + 0.032) - np.searchsorted(dt, dt - 0.032)
    p = dt[support > 0.75 * support.max()][0]
    p = np.median(dt[abs(dt - p) < 0.032])
    for _ in range(3):
        # Two strongest disjoint phase groups. Fit separate phases and a shared period.
        remain = mid.copy()
        label = []
        xv = []
        yv = []
        for k in range(2):
            diff = remain[:, None] - remain
            anchor = remain[
                np.argmax((abs(diff - p * np.round(diff / p)) < 0.30).sum(1))
            ]
            c = np.rint((remain - anchor) / p)
            take = abs(remain - anchor - c * p) < 0.30
            label.extend([k] * sum(take))
            xv.extend(c[take])
            yv.extend(remain[take])
            remain = remain[~take]
        A = np.column_stack([np.ones(len(xv)), label, xv])
        a, b, p = np.linalg.lstsq(A, yv, rcond=None)[0]
    return len(mid), p, min(b % p, (-b) % p), np.bincount(label)


def blocked(d, k, u, v):
    """Disk integrals via areas of overlapping circles weighted by ring intensity."""
    z = np.maximum(d, 1.0e-10)
    area = np.zeros_like(z)
    # Layers, with dense sampling near the stellar limb
    mu = np.linspace(1.0, 0.0, 401)
    r = np.sqrt(1 - mu**2)
    w = (mu[:-1] + mu[1:]) * 0.5
    I = 1 - u * (1 - w) - v * (1 - w) ** 2
    for a, weight in zip(r[1:], I - np.r_[I[1:], 0.0]):
        A = np.arccos(np.clip((z * z + a * a - k * k) / (2 * z * a), -1.0, 1.0))
        B = np.arccos(np.clip((z * z + k * k - a * a) / (2 * z * k), -1.0, 1.0))
        area += weight * (a * a * A + k * k * B - a * z * np.sin(A))
    return area / area.max()


@lru_cache(None)
def profile(n, kind, shape="kep"):
    s = STAR[n]
    zero, h = geometry(n, kind)
    t = np.linspace(-1.25 * h, 1.25 * h, 3601)
    x, y = state(s.binary, sum(s.m), zero + t - s.start)[:2]
    dist = np.hypot(x, y) / (s.r[kind] * RS)
    u, v = s.limb[kind]
    if shape == "red":
        u, v = 0.70 * u, 0.80 * v
    if shape == "flat":
        u = v = 0.0
    if shape == "mock":
        u, v = 0.24, 0.24
    depth = blocked(dist, s.r[1 - kind] / s.r[kind], u, v)
    integ = cumulative_trapezoid(depth, t, initial=0.0)

    def model(dt, w):
        return (np.interp(dt + w / 2, t, integ) - np.interp(dt - w / 2, t, integ)) / w

    return h, model


def events(n, x, mode):
    """One row per geometric opportunity per mission; includes gaps."""
    start, stop = x[0, 0], x[-1, 0]
    for k in [0, 1]:
        for c in range(310):
            base = ref(n, k, c)
            if start <= base <= stop:
                h = geometry(n, k)[1]
                idx = np.searchsorted(x[:, 0], base + np.array([-1, 1]) * 3 * h)
                yield k, c, x[slice(*idx)]


def measure(
    n,
    k,
    c,
    x,
    mode,
    shape=None,
    cor=False,
    quad=False,
    window=3.0,
    split=False,
    profile_err=False,
):
    # Profile from the published Kepler orbits, independent of the time shift.
    h, model = profile(n, k, shape or ("kep" if mode in ("sc", "lc") else "red"))
    base = ref(n, k, c)
    j = 3 if cor else 1
    ok = (
        (x[:, 5] == 0)
        & (x[:, j + 1] > 0)
        & np.isfinite(x[:, j : j + 2]).all(1)
        & (abs(x[:, 0] - base) < window * h)
    )
    r = x[ok]
    t = r[:, 0] - base
    out = dict(
        n=n,
        k=k,
        cycle=c,
        base=base,
        points=len(t),
        group=int(np.median(r[:, 6])) if len(t) else -1,
    )
    if not len(t):
        return dict(out, status="gap")
    w = np.median(r[:, 7]) / DAY
    sides = [sum((t * s > 0.08 * h) & (t * s < 0.95 * h)) * w / h for s in (-1, 1)]
    backs = [sum(t * s > 1.20 * h) * w / h for s in (-1, 1)]
    if min(sides) < 0.50:
        return dict(out, status="flank")
    if min(backs) < 0.45:
        return dict(out, status="baseline")
    norm = np.median(r[abs(t) > 1.2 * h, j])
    if norm <= 0:
        return dict(out, status="flux")
    y = r[:, j] / norm
    e = r[:, j + 1] / norm
    offsets = (
        [(r[:, 6] == g).astype(float) for g in np.unique(r[:, 6])[1:]] if split else []
    )
    A = np.column_stack(
        [np.ones(len(y)), t / h]
        + offsets
        + ([(t / h) ** 2] if quad else [])
        + [np.zeros(len(y))]
    )

    def score(s, final=False):
        A[:, -1] = -model(t - s / DAY, w)
        a = A / e[:, None]
        b = y / e
        cf = np.linalg.lstsq(a, b, rcond=None)[0]
        res = y - A @ cf
        cost = np.sum((res / e) ** 2)
        return (cost, cf, res) if final else cost

    fit = minimize_scalar(
        # Suppress platform-dependent roundoff in the bounded solver.
        lambda s: round(float(score(s)), 9),
        method="bounded",
        bounds=(-0.4 * h * DAY, 0.4 * h * DAY),
        options={"xatol": 0.002},
    )
    if not fit.success:
        raise RuntimeError("timing")
    d = fit.x
    chi, cf, res = score(d, True)
    err = np.sqrt(2 / max(1e-15, score(d + 1.0) + score(d - 1.0) - 2 * chi))
    if profile_err:
        from scipy.optimize import brentq

        def extent(sign):
            boundary = 0.4 * h * DAY - sign * d
            fn = lambda v: score(d + sign * v) - chi - 1.0
            return brentq(fn, 0.0, boundary) if fn(boundary) > 0 else np.inf

        err = max(extent(1), extent(-1))
    scale = np.sqrt(chi / (len(y) - len(cf) - 1))
    return dict(
        out,
        status="ok",
        sec=d,
        formal=err,
        err=err * max(1.0, scale),
        depth=cf[-1],
        res=np.std(res),
        chi=chi,
    )


def times(n, x, mode, **kwargs):
    return [measure(n, k, c, z, mode, **kwargs) for k, c, z in events(n, x, mode)]
