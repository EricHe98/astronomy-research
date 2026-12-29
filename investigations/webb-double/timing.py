"""TESS pulsation clocks. Times here are BJD_TDB - 2457000."""

import numpy as np
from sky import TAU, elements, orbit

FREQ = np.array([17.792354, 17.945470, 15.127640, 18.619852, 18.042427, 19.254772])
DAY = 86400.0
T0 = 2700.0


def compress(light, col=1, nseg=2):
    out = []
    for sec in np.unique(light[:, 4]):
        f = light[light[:, 4] == sec]
        bins = np.linspace(f[0, 0], f[-1, 0] + 1.0e-6, nseg + 1)
        for lo, hi in zip(bins[:-1], bins[1:]):
            keep = (f[:, 0] >= lo) & (f[:, 0] < hi) & np.isfinite(f[:, col])
            if keep.sum() < 150:
                continue
            t = f[keep, 0]
            y = f[keep, col]
            phi = TAU * (t[:, None] - T0) * FREQ
            A = np.c_[np.ones(len(t)), t - t.mean(), np.cos(phi), np.sin(phi)]
            b = np.linalg.lstsq(A, y, rcond=None)[0]
            z = b[2:8] + 1j * b[8:]
            # Effective timing per segment, also retain internal white-noise errors.
            se = np.std(y - A @ b) * np.sqrt(2 / len(t)) / abs(z) * DAY / (TAU * FREQ)
            out.append(np.r_[sec, t.mean(), len(t), np.angle(z), abs(z), se])
    return np.array(out)


def delays(c, mask=None):
    theta = c[:, 3:9]
    offset = np.angle(np.mean(np.exp(1j * (theta if mask is None else theta[mask])), axis=0))
    w = np.angle(np.exp(1j * (theta - offset)))
    return w * DAY / (TAU * FREQ), c[:, 15:21]


def shape(t, params):
    p, e, w, tp = params[:4]
    return orbit(t + 57000, elements(p, e, w, tp + 57000))[1]


def setup(c, mask=None, omit=None, common=False, weight="empirical", physical=False):
    if mask is None:
        mask = np.ones(len(c), bool)
    y, se = delays(c, mask)
    t = c[:, 1]
    cols = np.arange(6)
    if omit is not None:
        cols = cols[cols != omit]
    A = np.c_[np.ones(len(t)), (t - T0) / 1000]
    f = TAU * (t - T0) / 382.8
    H = np.c_[A, np.sin(f), np.cos(f)]
    r = y - H @ np.linalg.lstsq(H[mask], y[mask], rcond=None)[0]
    rms = np.std(r[mask], axis=0)
    err = (
        np.broadcast_to(rms, y.shape)
        if weight == "empirical"
        else (np.ones_like(y) if weight == "equal" else se)
    )
    keep = np.repeat(mask, len(cols))
    h = np.kron(A, np.eye(len(cols)))
    if common:
        h = np.c_[h, np.repeat(A[:, 1] ** 2, len(cols))]
    sig = err[:, cols].flatten()
    h = h / sig[:, None]
    v = y[:, cols].flatten() / sig
    hi = np.linalg.pinv(h[keep])
    base = hi @ v[keep]
    r = v - h @ base
    sig = sig.reshape(len(t), -1)
    scales = np.stack([cols < 3, -1 * (cols >= 3)], axis=1)[None, :, :] / sig[:, :, None]

    def calc(param, full=False):
        o = shape(t[:], param)
        d = (o[:, None, None] * scales).reshape(-1, 2)
        b = hi @ d[keep]
        d -= h @ b
        q = np.linalg.lstsq(d[keep], r[keep], rcond=None)[0]
        if physical and np.any(q < 0):
            from scipy.optimize import nnls

            q = nnls(d[keep], r[keep])[0]
        res = r - d @ q
        if not full:
            return res[keep]
        return (
            np.r_[param, q],
            res.reshape(len(t), -1) * sig,
            (h @ (base - b @ q)).reshape(len(t), -1) * sig,
            res[keep] @ res[keep],
        )

    return calc


def solve(c, mask=None, omit=None, common=False, weight="empirical", period=None, broad=False):
    from scipy.optimize import least_squares

    calc = setup(c, mask, omit, common, weight)

    # Search the circular frequency grid without fixing the ephemeris.
    def seed(p):
        yy = delays(c, mask)[0]
        t = c[:, 1]
        if mask is None:
            good = np.ones(len(t), bool)
        else:
            good = mask
        ph = TAU * (t - T0) / p
        cols = np.arange(6) != (-1 if omit is None else omit)
        v = yy[:, cols] @ np.r_[np.ones(3), -np.ones(3)][cols]
        H = np.c_[np.sin(ph), np.cos(ph), np.ones(len(t)), t - T0]
        b = np.linalg.lstsq(H[good], v[good], rcond=None)[0]
        return np.linalg.norm((v - H @ b)[good]), p, np.rad2deg(np.arctan2(b[1], b[0]))

    if period:
        starts = [seed(period)]
    elif broad:
        ranked = sorted([seed(p) for p in np.linspace(200, 650, 226)])
        starts = []
        for s in ranked:
            if all(abs(s[1] - q[1]) > 36 for q in starts):
                starts.append(s)
            if len(starts) == 5:
                break
    else:
        starts = [seed(383.0)]
    best = None
    for _, p, phi in starts:
        for w in [0.0, 90.0, 180.0, 270.0] if broad else [130.0]:
            tp = T0 + p * ((w - phi + 180) % 360 - 180) / 360
            initial = [p, 0.22, w, tp]

            def f(par):
                return calc([period, *par] if period else par)

            j = 1 if period else 0
            sol = least_squares(
                f,
                initial[j:],
                bounds=([200.0, 0.0, -540.0, 1700.0][j:], [650.0, 0.7, 650.0, 3700.0][j:]),
                x_scale=[50.0, 0.2, 60.0, 50.0][j:],
                max_nfev=150,
            )
            if not sol.success:
                continue
            par, rs, nuis, chi = calc([period, *sol.x] if period else sol.x, True)
            if par[4] < 0:
                par[2] += 180
                par[4:] *= -1
            par[2] %= 360
            par[3] = T0 + ((par[3] - T0 + par[0] / 2) % par[0] - par[0] / 2)
            if best is None or chi < best[-1]:
                best = par, rs, nuis, chi
    if best is None:
        raise ValueError("Kepler fit failed")
    return best
