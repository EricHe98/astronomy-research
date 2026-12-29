"""Eclipse profiles centred on historical predictions. Times and widths here in hours."""

from scipy.special import betainc, beta
import numpy as np
from scipy.optimize import least_squares
from calibrate import shift
from extract import extract
from obtain import CACHE

# Nominal full duration for setting cutout size, not fitted width.
SPAN = {6964043: 4.5, 5653126: 16.0, 5731312: 2.2, 8023317: 10.5}
# Forecast centre search ranges reflect the early Kepler residuals and extrapolation.
MAXSHIFT = {6964043: 2.5, 5653126: 3.0, 5731312: 0.65, 8023317: 2.0}
POWER = {6964043: 1.0, 5653126: 0.7, 5731312: 1.65, 8023317: 0.3}


def pulse(x, dt, fwhm, power):
    # Unit intrinsic height. Positive part of a chord raised to a power.
    h = fwhm / (2 * np.sqrt(1 - 0.5 ** (1 / power)))
    # Integrate the power profile analytically from exposure start to end.
    q = np.clip((x[:, None] + dt * np.array([-0.5, 0.5])) / h, -1, 1)
    v = np.sign(q) * betainc(0.5, power + 1, q * q)
    return h * 0.5 * beta(0.5, power + 1) * (v[:, 1] - v[:, 0]) / dt


def mad(x):
    return 1.4826 * np.median(abs(x - np.median(x)))


def design(x, k, order):
    return np.vander(x / SPAN[k], order + 1, increasing=True)


def fixed(x, y, dt, k, width, order=1, power=None):
    a = design(x, k, order)
    p = pulse(x, dt, width, power or POWER[k])
    b = np.linalg.lstsq(np.column_stack((a, -p)), y, rcond=None)[0]
    return b[-1], a @ b[:-1], p


def fit(x, y, dt, k, order=1, power=None):
    power = power or POWER[k]
    a = design(x, k, order)
    h = SPAN[k]
    # Estimate white noise from first differences, including the systematic floor.
    sigma = max(mad(np.diff(y)) / np.sqrt(2), 0.25)
    b = np.linalg.lstsq(a, y, rcond=None)[0]

    def residual(b):
        center, width, height = b[:3]
        return (y - a @ b[3:] + height * pulse(x - center, dt, width, power)) / sigma

    starts = []
    for c in np.linspace(-MAXSHIFT[k], MAXSHIFT[k], 9):
        for w in (0.32 * h, 0.60 * h, 0.90 * h):
            p = pulse(x - c, dt, w, power)
            m = np.column_stack((-p, a))
            z = np.linalg.lstsq(m, y, rcond=None)[0]
            starts.append(
                (np.sum((m @ z - y) ** 2) + max(-z[0], 0) ** 2, np.r_[c, w, z])
            )
    ini = min(starts, key=lambda v: v[0])[1]
    bound = MAXSHIFT[k]
    result = least_squares(
        residual,
        ini,
        bounds=(
            [-bound, 0.13 * h, -np.inf] + [-np.inf] * len(b),
            [bound, 1.25 * h, np.inf] + [np.inf] * len(b),
        ),
        loss="soft_l1",
        f_scale=2.5,
        x_scale="jac",
        max_nfev=250,
    )
    if not result.success:
        return np.r_[np.full(3, np.nan), np.full(3, np.inf), sigma, np.nan]
    c, w, d = result.x[:3]
    normal = result.jac.T @ result.jac
    if (
        np.linalg.cond(normal) > 1.0e10
        or abs(c) > bound - 0.0001
        or min(w - 0.13 * h, 1.25 * h - w) < 1.0e-4
    ):
        e = np.full(3, np.inf)
    else:
        e = np.sqrt(np.diag(np.linalg.inv(normal))[:3]) * max(1, mad(result.fun))
    return np.array([c, w, d, *e, sigma, mad(result.fun) * sigma])


def covered(x, dt, k):
    h = SPAN[k]
    # Need an observed middle and both flanks. Gaps at the midpoint can mimic shallow events.
    return all(
        np.count_nonzero((x >= lo * h) & (x < hi * h))
        >= max(1, np.floor(0.60 * (hi - lo) * h / dt))
        for lo, hi in [(-1.7, -0.7), (-0.7, -0.2), (-0.2, 0.2), (0.2, 0.7), (0.7, 1.7)]
    )


def windows(k, s, orbit, coef, phase_h=0):
    z = extract(k, s)
    if z is None:
        return
    t, f, xy, clean, sky, det = z
    dt = np.median(np.diff(t)) * 24
    for center, j, b, depth, width in orbit:
        c = center + shift(center, k, coef) + phase_h / 24
        if c < t.min() - dt / 48 or c > t.max() + dt / 48:
            continue
        u = abs(t - c) * 24 < 1.7 * SPAN[k]
        x = (t[u] - c) * 24
        base = abs(x) > 0.7 * SPAN[k]
        norm = np.median(f[u][base], axis=0) if base.any() else np.zeros(f.shape[1])
        good = covered(x, dt, k) and np.all(norm > 0)
        yield (
            int(j),
            c,
            depth,
            width,
            x,
            (f[u] / np.where(norm > 0, norm, 1) - 1) * 1000,
            dt,
            good,
            clean[u],
            xy,
            sky[u],
        )


if __name__ == "__main__":
    from obtain import keys

    for k, m, s in keys("early"):
        if m == "K":
            continue
        orbit = np.load(CACHE / f"orbit{k}.npy")
        coef = np.load(CACHE / f"coef{k}.npy")
        for j, c, d, w, x, y, dt, ok, *_ in windows(k, s, orbit, coef):
            r = fit(x, y[:, 0], dt, k) if ok else None
            print(k, s, j, round(c, 2), round(d, 1), np.round(r, 2) if ok else "gap")
