"""Matched velocity windows in heliocentric vacuum wavelengths. Flux unit 1e-14 cgs."""

import numpy as np

from legacy import CIV, WINDOWS, C

PAIRS = {
    "C": (CIV, (1542, 1557)),
    "O": (np.array([1660.809, 1666.150]), (1656, 1670)),
    "N": (np.array([1238.821, 1242.804]), (1233, 1249)),
    "Si": (np.array([1393.755, 1402.770]), (1388, 1408)),
}


def extract(path):
    from astropy.io import fits

    with fits.open(path) as h:
        primary = h[0].header
        assert primary["INSTRUME"] == "COS" and primary["PROPOSID"] == 17451
        assert (
            primary["ASN_ID"].lower() == path.name[:9]
            and primary["FILENAME"].lower() == path.name
        )
        seg = h[1]
        result = {}
        for t in seg.data:
            x = t["WAVELENGTH"]
            for key, (_, limits) in PAIRS.items():
                m = (x >= limits[0] - 4) & (x <= limits[1] + 4)
                if not (x.min() < limits[0] and x.max() > limits[1]):
                    continue
                assert (
                    x[m].min() < limits[0]
                    and x[m].max() > limits[1]
                    and key not in result
                )
                result[key] = np.vstack(
                    (
                        x[m],
                        t["FLUX"][m].astype(float) * 1e14,
                        t["ERROR"][m].astype(float) * 1e14,
                        t["DQ"][m],
                        t["DQ_WGT"][m],
                    )
                )
        return result


def weights(
    spec, key="C", window=WINDOWS[0], continuum="linear", shift=0, split=-60, relative=0
):
    # Every band and sideband enters linearly. Propagate the shared continuum.
    x, f, e, q, wt = spec
    lines, (a, b) = PAIRS[key]
    v = C * (x[None, :] / lines[:, None] - 1) - shift
    v[1] -= relative
    m = (v >= window[0]) & (v <= window[1])
    ok = (q.astype(int) & 8346 == 0) & (wt > 0) & np.isfinite(f + e)
    assert np.all(ok[m.any(axis=0)]), "missing line pixels"
    blue = m & (v < split)
    base = (x >= a) & (x <= b) & ok & ~m.any(axis=0)
    if continuum == "outer":
        base &= (x < lines[0] - 1.5) | (x > lines[1] + 1.5)
    elif continuum == "local":
        base &= (x >= lines[0] - 2.2) & (x <= lines[1] + 2.2)
        base &= (x < lines[0] - 1.25) | (x > lines[1] + 1.25)
    elif continuum not in ("linear", "flat"):
        raise ValueError(continuum)
    assert base.sum() >= 20
    A = np.column_stack([np.ones(len(x)), x - lines.mean()])[
        :, : 1 if continuum == "flat" else 2
    ]
    L = np.vstack([m, blue, m & (v >= split) & (v < 30)]) * np.gradient(x)
    D = L.copy()
    D[:, base] -= (L @ A) @ np.linalg.pinv(A[base])
    return D, A @ np.linalg.lstsq(A[base], f[base], rcond=None)[0]


def metrics(spec, key="C", **cfg):
    D, _base = weights(spec, key, **cfg)
    _x, f, e, _q, _wt = spec
    a = D @ np.nan_to_num(f)
    # ratio, excess fraction of each line on short-wavelength side, and local ratios
    u, v, p, r, b, d = a
    R = np.array([u / v, p / u - r / v, p / r, b / d])
    jac = np.array(
        [
            [1 / v, -u / v**2, 0, 0, 0, 0],
            [-p / u**2, r / v**2, 1 / u, -1 / v, 0, 0],
            [0, 0, 1 / r, -p / r**2, 0, 0],
            [0, 0, 0, 0, 1 / d, -b / d**2],
        ]
    )
    se = np.linalg.norm((jac @ D) * np.nan_to_num(e), axis=1)
    return a, R, se


def stress():
    return [
        {},
        {"window": WINDOWS[1]},
        {"window": WINDOWS[2]},
        {"continuum": "flat"},
        {"continuum": "outer"},
        {"continuum": "local"},
        {"shift": -15},
        {"shift": 15},
        {"relative": -5},
        {"relative": 5},
    ]


def displaced(x, f, err, dq, wt):
    # Disjoint 15 A regions on segment B. Some contain real unrelated features.
    # Each translated spectrum retains its observed wavelength sampling and flags.
    result = []
    for start in np.r_[np.arange(1422.0, 1542.0, 15.0), 1557.0, 1572.0]:
        m = (x >= start) & (x < start + 15.0)
        if m.sum() < 1100:
            continue
        s = np.vstack(
            [x[m] - start + 1542, f[m] * 1e14, err[m] * 1e14, dq[m], wt[m]]
        ).astype(float)
        result.append((start, s))
    return result


def inject(target, controls):
    """Challenge a same-shape doublet on real backgrounds. The block is one region."""
    from scipy.ndimage import gaussian_filter1d

    rng = np.random.default_rng(17451)
    x, f, _, _, _ = target
    base = weights(target)[1]
    # Use a smoothed version of 1551 as the common input, tapered to avoid its neighbor.
    # Width and systemic offset vary per draw, while the line ratio is fixed.
    v = C * (x / CIV[1] - 1)
    sm = gaussian_filter1d(f - base, 2.5).clip(min=0)
    sm *= np.clip((242 - abs(v + 30)) / 32, 0, 1)
    scale = metrics(target)[0][1]
    out = []
    for idx, spec in controls:
        x, f, _e, _q, _wt = spec
        try:
            D, _ = weights(spec)
        except AssertionError:
            continue
        vv = C * (x[None, :] / CIV[:, None] - 1)
        for j in range(32):
            width = rng.uniform(0.8, 1.12)
            dv = rng.uniform(-25, 25)
            shape = np.interp((vv - dv) / width, v, sm)
            shape *= scale / np.trapezoid(shape, x, axis=1)[:, None]
            for rho in [0.6, 1.0, 1.21, 2.0]:
                signal = rho * shape[0] + shape[1]
                # Conservative photon variance from the observed line. Background already noisy.
                a = D @ (
                    f + signal + rng.standard_normal(len(x)) * np.sqrt(signal * 0.20)
                )
                u, r, p, t, b, d = a
                out.append([idx, j, rho, u, r, u / r, p / u - t / r, b / d])
    return np.array(out)
