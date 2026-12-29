"""Injections of a limb-darkened disc, disjoint phases and sector diagnostics."""

from profiles import *
from obtain import keys
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss


def physical(b, w, u=0.6):
    """Numerical stellar annuli occulted by companion, relative to central loss.
    Returns intrinsic FWHM and an antiderivative in hours, for exposure averaging.
    """
    from scipy.integrate import cumulative_trapezoid
    from dynamics import SYSTEMS

    r1, r2 = SYSTEMS[5731312][5]
    ratio = r2 / r1
    t = np.linspace(-0.51, 0.51, 1001) * w
    r, wt = leggauss(160)
    r = (r + 1) / 2
    wt = wt * r * (1 - u + u * np.sqrt(1 - r * r))
    d = (1 + ratio) * np.sqrt(b * b + (1 - b * b) * (2 * t[:, None] / w) ** 2)
    theta = np.arccos(np.clip((r * r + d * d - ratio * ratio) / (2 * r * d), -1, 1))
    loss = theta @ wt
    loss /= loss.max()
    fw = -2 * np.interp(0.5, loss[:501], t[:501])
    return fw, t, cumulative_trapezoid(loss, t, initial=0.0)


def averaged(x, dt, curve):
    _, t, area = curve
    return (np.interp(x + dt / 2, t, area) - np.interp(x - dt / 2, t, area)) / dt


def background(z, orbit, coef, k, n=28):
    t, f, *_ = z
    m = SPAN[k] * 1.7
    dt = np.median(np.diff(t)) * 24
    centers = orbit[:, 0] + shift(orbit[:, 0], k, coef)
    centers = centers[(centers > t.min() - 2) & (centers < t.max() + 2)]
    rng = np.random.default_rng(119 + k + int(t[0]))
    use = []
    # Do not pick quiet parts. Disjoint time windows with the same coverage rule.
    for c in rng.permutation(t)[:: max(1, len(t) // 800)]:
        if np.min(abs(centers - c)) * 24 < 1.7 * m or any(
            abs(c - p) * 24 < 2 * m for p in use
        ):
            continue
        mask = abs(t - c) * 24 < m
        x = (t[mask] - c) * 24
        if not covered(x, dt, k):
            continue
        y = f[mask, 0]
        use.append(c)
        yield x, 1000 * (y / np.median(y[abs(x) > 0.7 * SPAN[k]]) - 1), dt
        if len(use) == n:
            break


def trials(records, s):
    rng = np.random.default_rng(56000 + s)
    truth = [
        (0, 0.87, 1.5),
        (10, 0.93, 1.1),
        (23, 0.87, 1.5),
        (50, 0.76, 1.95),
        (72, 0.73, 2.08),
    ]
    out = []
    for depth, b, w in truth:
        curves = [physical(b, w, u) for u in (0.4, 0.8)]
        for i, (x, y, dt) in enumerate(records):
            c = rng.uniform(-0.20, 0.20)
            curve = curves[i % 2]
            flux = y - depth * averaged(x - c, dt, curve)
            fitv = fit(x, flux, dt, 5731312)
            out.append([s, i, depth, c, curve[0], *fitv])
    return np.array(out)


def stats(v):
    for depth in np.unique(v[:, 2]):
        q = v[v[:, 2] == depth]
        hit = (
            (q[:, 7] >= 10)
            & (q[:, 7] > 3 * q[:, 10])
            & ((depth == 0) | (abs(q[:, 5] - q[:, 3]) < 0.35))
        )
        print(
            int(depth),
            int(hit.sum()),
            "of",
            len(q),
            "fail",
            np.isnan(q[:, 5]).sum(),
            "dD,dW 16 50 84",
            np.round(
                np.nanpercentile(
                    np.c_[q[:, 7] - depth, q[:, 6] - q[:, 4]], [16, 50, 84], axis=0
                ).T.ravel(),
                3,
            ),
        )


if __name__ == "__main__":
    import sys

    allv = []
    for k, m, s in keys(sys.argv[1]):
        if m == "K" or k != 5731312:
            continue
        orbit = np.load(CACHE / f"orbit{k}.npy")
        coef = np.load(CACHE / f"coef{k}.npy")
        z = extract(k, s)
        if z is None:
            continue
        records = list(background(z, orbit, coef, k))
        v = trials(records, s)
        print("sector", s, flush=True)
        stats(v)
        allv.append(v)
    print("pooled")
    stats(np.concatenate(allv))
