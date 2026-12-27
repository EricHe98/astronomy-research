"""Sky and clock projections. Time is JD - 2400000. Lengths are AU or mas."""

import numpy as np

EPOCH = 57936.875
RAD = np.pi / 180.0
TAU = np.pi * 2
AU = 1731.45684
LIGHT = 499.004784


def elements(p, e, w, tp, i=90, node=0, K=1, plx=1):
    return np.array([p, e, RAD * w, TAU * (EPOCH - tp) / p, RAD * i, RAD * node, K, plx])


def orbit(t, z):
    p, e, w, m = np.moveaxis(np.asarray(z)[..., :4], -1, 0)[..., None]
    M = m + TAU * (t - EPOCH) / p
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(10):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x = np.cos(E) - e
    y = np.sqrt(1 - e**2) * np.sin(E)
    return x * np.cos(w) - y * np.sin(w), x * np.sin(w) + y * np.cos(w)


def projected(z):
    return z[..., 6] * z[..., 0] * np.sqrt(1 - z[..., 1] ** 2) / (TAU * AU)


def sky(x, z):
    U, V = orbit(x[:, 0], z)
    theta = x[:, 1] * RAD - z[..., 5, None]
    return (U * np.cos(theta) + V * np.cos(z[..., 4, None]) * np.sin(theta)) * (
        projected(z) * z[..., 7] / np.sin(z[..., 4])
    )[..., None]


def delay(t, z):
    return orbit(t, z)[1] * (LIGHT * projected(z))[..., None]


def select(a, bright=False, allccd=False):
    x = np.array(a).copy()
    if allccd:
        x[:, 3:5] = x[:, 6:8]
    else:
        x = x[x[:, 5] >= 3]
    x[:, 4] = np.hypot(x[:, 4], 0.25 if bright else 0.045)
    return x


def plate(x):
    t, th, par = x[:, :3].T
    n, e = np.cos(th * RAD), np.sin(th * RAD)
    yr = (t - EPOCH) / 365.25
    return np.c_[n, e, yr * n, yr * e, par]


def fit(x, extra=None, sub=0.0):
    A = plate(x)
    if extra is not None:
        A = np.column_stack((A, extra))
    B = A / x[:, 4, None]
    y = (x[:, 3] - sub) / x[:, 4]
    v = np.linalg.lstsq(B, y, rcond=None)[0]
    r = y - B @ v
    return r @ r, v, r


def scan(x):
    A = plate(x) / x[:, 4, None]
    q = np.linalg.qr(A)[0]
    y = x[:, 3] / x[:, 4]
    r = y - q @ (q.T @ y)
    f = np.linspace(1 / 1000, 1 / 100, 2600)
    ph = TAU * f[:, None] * (x[:, 0] - EPOCH)
    H = np.stack([np.sin(ph), np.cos(ph)], axis=-1) / x[:, 4, None]
    B = np.concatenate([H * A[None, :, j, None] * x[None, :, 4, None] for j in [0, 1]], axis=-1)
    B -= q @ (q.T @ B)
    L = B.swapaxes(1, 2)
    h = L @ r
    gain = np.sum(h * np.linalg.solve(L @ B, h[..., None])[..., 0], axis=1)
    j = np.argmax(gain)
    return 1 / f[j], gain[j], r @ r


def ti(x, z):
    U, V = orbit(x[:, 0], z)
    n, e = plate(x)[:, :2].T
    return np.stack([U * n, U * e, V * n, V * e], axis=-1)


def orient(x, z):
    chisq, b, r = fit(x, ti(x, z))
    M = b[5:].reshape(2, 2)
    a = np.linalg.svd(M, compute_uv=False)[0]
    inc = np.arccos(np.clip(np.linalg.det(M) / a**2, -1.0, 1.0)) / RAD
    return np.array([chisq, b[4], a, inc])


BH3 = elements(4253.1, 0.7291, 77.34, 58177.39, 110.580, 136.236, 56.85, 1.6933)
T0 = {"T": (227.5494, 55370.60), "RS": (453.6, 45043.54), "V": (747.63, 56979.0)}


def circular(x, P, tc):
    ph = TAU * (x[:, 0] - tc) / P
    n, e = plate(x)[:, :2].T
    return np.c_[np.sin(ph) * n, np.sin(ph) * e, -np.cos(ph) * n, -np.cos(ph) * e]


def free(x, p, tc):
    chi, b, r = fit(x, circular(x, p, tc))
    U, S, V = np.linalg.svd(b[-4:].reshape(2, 2))
    a = S[0]
    ci = np.linalg.det(b[-4:].reshape(2, 2)) / a**2
    sign = 1 if U[0, 0] >= 0 else -1
    shift = np.arctan2(*((sign * U[:, 0])[::-1])) / TAU
    node = np.arctan2(*((sign * V[0])[::-1])) / RAD % 360
    return np.r_[chi, b[4], a, np.arccos(np.clip(ci, -1, 1)) / RAD, node, shift]


def spatial(x, shift=0.0, period=453.6, e=0, w=135):
    # Positive phase = later inferior conjunction. +Z recedes from observer.
    tc = 45043.54 + 453.6 * shift
    nu = -np.pi / 2 - w * RAD
    E = np.arctan2(np.sqrt(1 - e * e) * np.sin(nu), e + np.cos(nu))
    tp = tc - period * (E - e * np.sin(E)) / TAU
    return ti(x, elements(period, e, w, tp))


def solve(x, shift=0.0, period=453.6, e=0, nuis=None, i0=None, pa0=None):
    from scipy.optimize import least_squares

    W = spatial(x, shift, period, e)
    X = plate(x)
    if nuis is not None:
        X = np.column_stack([X, nuis])

    def model(t):
        a, i, n = t
        if i0 is not None:
            i = i0
        if pa0 is not None:
            n = pa0
        u, v = np.cos(n * RAD), np.sin(n * RAD)
        return a * (W @ np.r_[u, v, np.cos(i * RAD) * np.array([-v, u])])

    A = X / x[:, 4, None]
    B = np.linalg.pinv(A)

    def diff(t, all_=False):
        y = (x[:, 3] - model(t)) / x[:, 4]
        b = B @ y
        r = y - A @ b
        return (b, r) if all_ else r

    # Use linear TI fit to initialize direction. Positive amplitude, allow either pole.
    k = fit(x, W)[1][5:7]
    init = [np.linalg.norm(k), 80.0, np.arctan2(k[1], k[0]) / RAD]
    z = least_squares(diff, init, bounds=([0, 0, -720], [np.inf, 180, 720]), ftol=1.0e-11)
    assert z.success
    b, r = diff(z.x, True)
    a, i, n = z.x
    return np.r_[r @ r, b[4], a, i if i0 is None else i0, (n if pa0 is None else pa0) % 360], r


def experiments(a, phase):
    x = select(a)
    t = x[:, 0]
    p, tc = T0["RS"]
    out = {}

    def add(k, y, **kw):
        out[k] = solve(y, phase, **kw)[0]

    add("RV", x)
    for d in [0.0, -0.03, 0.03]:
        out[f"shift{d}"] = solve(x, d)[0]
    for P in [453.2, 454.0]:
        out[str(P)] = solve(x, phase + (P - p) * round((t.mean() - tc) / p) / p, period=P)[0]
    add("eccentric", x, e=0.14)
    for label, m in [
        ("early", t < EPOCH),
        ("late", t >= EPOCH),
        ("gate10", x[:, 12] == 10),
        ("clean", x[:, 9] == 0),
        ("f0", x[:, 13] == 0),
        ("f1", x[:, 13] == 1),
    ]:
        if m.sum() > 12:
            add(label, x[m])
    add("allCCD", select(a, allccd=True))
    add("FoV", x, nuis=x[:, 13])
    add("gate", x, nuis=x[:, 12])
    good = x[:, 11] > 0
    y = x[good]
    col = y[:, 11] - np.mean(y[:, 11])
    add("chromatic", y, nuis=np.c_[col, col * y[:, 14]])
    inv = np.median(x[:, 10]) / x[:, 10] - 1
    add(
        "dilution",
        x,
        nuis=inv
        * (
            spatial(x, phase)
            @ np.r_[np.cos(out["RV"][4] * RAD), np.sin(out["RV"][4] * RAD), 0.0, 0.0]
        ),
    )
    add("bright", x[x[:, 10] >= np.median(x[:, 10])])
    add("faint", x[x[:, 10] < np.median(x[:, 10])])
    return out


def field(scans):
    # No pruning comparison stars by astrometric quality or variability.
    p, tc = T0["RS"]
    rows = []
    for a in scans:
        x = select(a)
        count = len(x)
        row = [count]
        for inj in [False, True]:
            if inj:
                # Noncircular orbit on genuine scans. a is the intrinsic photocentre semi-axis.
                x = x.copy()
                x[:, 3] += spatial(x, 0.0, e=0.10) @ (
                    0.19 * np.r_[-1.0, 0.0, 0.0, -np.cos(70 * RAD)]
                )
            h, improve, total = scan(x)
            z = free(x, p, tc)
            s = solve(x)[0]
            row.extend([h, improve, total, total - z[0], 1 - z[0] / total, *s[2:]])
        rows.append(row)
    return np.array(rows)
