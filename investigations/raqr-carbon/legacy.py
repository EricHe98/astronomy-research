"""The 1980s C IV experiment. Work in vacuum Angstroms and 1e-14 cgs."""

import numpy as np

C = 299792.458
CIV = np.array([1548.204, 1550.781])
WINDOWS = [(-210, 150), (-160, 100), (-250, 200)]
TEST = ["swp31102", "swp29543"]
ORDERS = [89] + [i for i in range(78, 101) if i != 89]


def iue(path):
    from astropy.io import fits

    with fits.open(path) as h:
        assert h[0].header["DISPERSN"] == "HIGH" and h[0].header["CAMERA"] == "SWP"
        assert int(path.stem[3:]) == int(h[0].header["IMAGE"])
        out = []
        for order in ORDERS:
            t = h[1].data
            r = t[t["ORDER"] == order][0]
            # MXHI is already heliocentric. STARTPIX is one-based, not the front of the vector.
            j = np.arange(768)
            w = r["WAVELENGTH"] + (j + 1 - r["STARTPIX"]) * r["DELTAW"]
            ok = (
                (r["RIPPLE"] != 0)
                & (j >= r["STARTPIX"] - 1)
                & (j < r["STARTPIX"] - 1 + r["NPOINTS"])
            )
            q = np.where(ok, r["QUALITY"], -2)
            f = r["ABS_CAL"].astype(float) * 1e14
            step = w[1] - w[0]
            out.append((w[0], step, f, q))
        return out


def samples(rec):
    w0, d, f, q = rec
    return w0 + d * np.arange(len(f)), f, q


def stat(
    w, f, q, window=WINDOWS[0], lines=CIV, limits=(1542, 1557), flag="raw", flat=False
):
    x = w - lines.mean()
    v = C * (w[None, :] / lines[:, None] - 1)
    mask = (v >= window[0]) & (v <= window[1])
    zone = (w >= limits[0]) & (w <= limits[1])
    keep = np.isfinite(f) & (q == 0)
    bg = zone & ~mask.any(axis=0) & keep
    assert bg.sum() >= 20
    base = np.polyval(np.polyfit(x[bg], f[bg], 0 if flat else 1), x)
    z = f - base
    if flag == "interp":
        z = np.interp(w, w[keep], z[keep])
    elif flag == "omit":
        z = np.where(keep, z, 0)
    elif flag != "raw":
        raise ValueError(flag)
    dw = np.gradient(w)
    a = mask @ (z * dw)
    return a


def calibrate(records):
    # Real backgrounds. Only the injected width and kinematics are simulated.
    # All 22 neighboring orders, including line-rich controls, are retained.
    rows = []
    for name in TEST:
        spec = records[name]
        w, f, q = samples(spec[0])
        vals = []
        for kw in (
            {},
            {"flag": "omit"},
            {"flag": "interp"},
            {"flat": True},
            {"window": WINDOWS[1]},
            {"window": WINDOWS[2]},
        ):
            a = stat(w, f, q, **kw)
            vals.append([*a, a[0] / a[1]])
        print(name, "raw, omit, interpolate, flat, narrow, wide")
        print(np.round(vals, 3))
        rows.append(vals)
        result = []
        for rec in spec[1:]:
            w, f, q = samples(rec)
            # Place the mock pair at the same detector columns for different orders.
            scale = w[310] / CIV.mean()
            pair = CIV * scale
            limits = np.array([1542, 1557]) * scale
            z = stat(w, f, q, lines=pair, limits=limits)
            result.append(z)
        result = np.array(result)
        print(
            "Offset-pair differences, median, SD, 16 & 84 pct",
            np.round(
                [
                    np.median(result[:, 0] - result[:, 1]),
                    np.std(result[:, 0] - result[:, 1], ddof=1),
                    *np.percentile(result[:, 0] - result[:, 1], [16, 84]),
                ],
                2,
            ),
        )
        rng = np.random.default_rng(1988)
        sims = []
        for j, rec in enumerate(spec[1:]):
            w, f, q = samples(rec)
            scale = w[310] / CIV.mean()
            pair = CIV * scale
            limits = np.array([1542, 1557]) * scale
            v = C * (w[None, :] / pair[:, None] - 1)
            for rep in range(16):
                cen = rng.uniform(-115, 0)
                width = rng.uniform(22, 60)
                shape = 0.65 * np.exp(-0.5 * ((v - cen) / width) ** 2) + 0.35 * np.exp(
                    -0.5 * ((v - cen + 47) / (width * 0.85)) ** 2
                )
                shape /= np.trapezoid(shape, w)[:, None]
                for ratio in (0.6, 1.0, 2.0):
                    model = shape.T @ np.array([ratio, 1.0]) * abs(rows[-1][0][1])
                    a = stat(w, f + model, q, lines=pair, limits=limits)
                    sims.append((j, rep, ratio, *a))
        sims = np.array(sims)
        for ratio in (0.6, 1.0, 2.0):
            a = sims[sims[:, 2] == ratio, 3:]
            print(
                "Injected",
                ratio,
                "nonpositive, below unity, as inverted as central or more",
                np.sum(np.min(a, axis=1) <= 0),
                np.sum(a[:, 0] < a[:, 1]),
                np.sum((a[:, 1] > 0) & (a[:, 0] <= rows[0][0][2] * a[:, 1])),
                len(a),
            )
    return np.array(rows)
