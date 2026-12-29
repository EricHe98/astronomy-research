"""Direct two-epoch fits to common-detector exposures, including incomplete stamps."""

import concurrent.futures as cf
import io

import numpy as np
from scipy.ndimage import map_coordinates

from motion import correlate
from obtain import WCS, C, fits, headers, part
from register import AXIS, DEG, DX, SKY, XY


def ids(b, j):
    if b == "212":
        return (
            ["jw01257003001_02105_00004_nrcb2_cal.fits"]
            if not j
            else [f"jw04531001001_03101_{i:05}_nrca4_cal.fits" for i in (3, 4)]
        )
    return [
        f"jw01257003001_02103_{i:05}_nrcblong_cal.fits"
        if not j
        else f"jw04531001001_03101_{i:05}_nrcalong_cal.fits"
        for i in range(1, 5)
    ]


def quality(fn, h, k, lo, hi):
    """Fetch the calibrated DQ rows. JWST stores unsigned masks as offset int32."""
    nx, ny = h["NAXIS1"], h["NAXIS2"]
    assert 0 <= lo < hi <= ny
    for ext in ("ERR", "DQ"):
        start = k + 2880 * ((nx * ny * 4 + 2879) // 2880)
        f = io.BytesIO(part((fn, start, start + 14400)))
        h = fits.Header.fromfile(f)
        assert (h["EXTNAME"], h["NAXIS1"], h["NAXIS2"], abs(h["BITPIX"])) == (
            ext,
            nx,
            ny,
            32,
        )
        k = start + f.tell()
    assert h["BITPIX"] == 32 and h["BZERO"] == 2**31 and h["BSCALE"] == 1
    raw = part((fn, k + 4 * nx * lo, k + 4 * nx * hi))
    return np.frombuffer(raw, dtype=">u4").reshape(-1, nx) ^ np.uint32(2**31)


def boxes(b, fn, base, clean=False):
    _main, h, k = headers(part((fn, 0, 115200)))
    w = WCS(h, fix=False)
    dx = DX[b]
    n = int(np.ceil(2.50 / dx))
    xy = np.arange(-n, n + 1) * dx
    offsets = np.stack(np.meshgrid(xy, xy), -1)
    coords = SKY + (XY[7:9, None, None, :] + base + offsets) / DEG
    uv = w.all_world2pix(coords.reshape(-1, 2), 0).reshape(coords.shape)
    nx = h["NAXIS1"]
    lo, hi = int(uv[..., 1].min()) - 6, int(uv[..., 1].max()) + 7
    start, stop = k + lo * nx * 4, k + hi * nx * 4
    im = np.frombuffer(part((fn, start, stop)), dtype=">f4").reshape(-1, nx)
    co = (uv - [0, lo]).transpose(3, 0, 1, 2)[::-1]
    import scipy.ndimage as nd

    if clean:
        dq = quality(fn, h, k, lo, hi)
        ok = np.isfinite(im) & (dq == 0)
        valid = map_coordinates(ok.astype(float), co, order=1) > 1 - 1e-9
        stamp = map_coordinates(np.where(ok, im, 0.0).astype("f"), co, order=1)
        return np.where(valid, stamp, np.nan)
    good = nd.minimum_filter(np.isfinite(im).astype(float), 3)
    valid = map_coordinates(good, co, order=1) > 0.999
    stamp = map_coordinates(np.nan_to_num(im.astype("f")), co, order=3)
    return np.where(valid, stamp, np.nan)


def build(b, clean=False):
    d = np.load(C / f"{b}.npz")
    ties = d["ties"]
    roll = np.median(ties[:, 5:7] - ties[:, :2], axis=0)
    with cf.ThreadPoolExecutor(2 if clean else 4) as pool:
        pairs = [
            [pool.submit(boxes, b, fn, roll * j, clean) for fn in ids(b, j)]
            for j in [0, 1]
        ]
        frames = [np.stack([p.result() for p in q]) for q in pairs]
    return frames


def native(mosaics, frames, b):
    from scipy.ndimage import shift

    dx = DX[b]
    aligned = [[], []]
    for j, q in enumerate(frames):
        for z in q:
            a = np.stack(
                [
                    correlate(np.stack([t, v]), dx, 1.2)
                    for t, v in zip(mosaics[7:9, j], z)
                ]
            )
            center = a[:, :2].mean(0)
            out = []
            for im in z:
                ok = (
                    shift(np.isfinite(im).astype(float), -center[::-1] / dx, order=1)
                    > 0.999
                )
                out.append(
                    np.where(
                        ok,
                        shift(np.nan_to_num(im), -center[::-1] / dx, order=3),
                        np.nan,
                    )
                )
            aligned[j].append(np.stack(out))
    values = []
    for left in aligned[0]:
        for right in aligned[1]:
            a = np.stack(
                [correlate(np.stack([t, v]), dx, 1.3) for t, v in zip(left, right)]
            )
            values.append((a[0, :2] - a[1, :2]) @ AXIS)
    return np.array(values)


def overlap(pair, dx):
    """Translation on the intersection of good native pixels at each shift."""
    from scipy.ndimage import gaussian_filter, spline_filter
    from scipy.optimize import minimize
    from scipy.signal import fftconvolve

    good = np.isfinite(pair).astype(float)

    def smooth(s):
        sigma = (0, s / dx, s / dx)
        return gaussian_filter(np.nan_to_num(pair.astype(float)), sigma) / np.maximum(
            1.0e-10, gaussian_filter(good, sigma)
        )

    a, b = smooth(0.038) - smooth(0.26)
    u = (np.arange(len(a)) - len(a) // 2) * dx
    x, y = np.meshgrid(u, u)
    weight = np.clip(4 * (1 - np.hypot(x, y) / 1.3), 0, 1)
    weight /= weight.sum()
    weight *= good[0]

    def conv(p, q):
        return fftconvolve((weight * p)[::-1, ::-1], good[1] * q, mode="same")

    s = np.maximum(conv(1, 1), 1.0e-12)
    u1, v1 = conv(a, 1), conv(1, b)
    ab = conv(a, b) - u1 * v1 / s
    score = ab / np.sqrt(
        np.maximum(
            1.0e-20, (conv(a * a, 1) - u1 * u1 / s) * (conv(1, b * b) - v1 * v1 / s)
        )
    )
    score[(np.maximum(abs(x), abs(y)) > 0.35) | (s < 0.25)] = -np.inf
    if not np.isfinite(score).any():
        return np.full(4, np.nan)
    m, n = np.unravel_index(np.argmax(score), score.shape)
    j, i = np.nonzero(weight > 0)
    w = weight[j, i]
    f = a[j, i]
    spline = spline_filter(b)

    def objective(v, full=False):
        loc = [j + v[1], i + v[0]]
        z = map_coordinates(spline, loc, order=3, prefilter=False)
        q = w * map_coordinates(good[1], loc, order=1)
        h = q.sum()
        if h < 0.25:
            return 2.0
        q /= h
        z -= q @ z
        t = f - q @ f
        cost = -(q * t) @ z / np.sqrt(((q * t) @ t) * ((q * z) @ z))
        return np.r_[v * dx, -cost, h] if full else cost

    fit = minimize(
        objective,
        np.array([u[n], u[m]]) / dx,
        method="Nelder-Mead",
        bounds=[(-0.35 / dx, 0.35 / dx)] * 2,
        options={"maxfev": 1200, "xatol": 1.0e-5, "fatol": 1.0e-8},
    )
    if not fit.success:
        raise ArithmeticError(fit.message)
    return objective(fit.x, True)


def direct(frames, b):
    return np.array(
        [
            [overlap(np.stack([x, y]), DX[b]) for x, y in zip(left, right)]
            for left in frames[0]
            for right in frames[1]
        ]
    )


def mask_injections(stamps, clean, b):
    """Forward-translate each mosaic texture and replay the actual DQ footprints."""
    from scipy.ndimage import shift

    dx = DX[b]
    truth = stamps[7:9, 0].astype(float)
    assert np.isfinite(truth).all()
    estimates = []
    for closing in (0.0, 0.128):
        late = np.stack(
            [
                shift(
                    scene,
                    (AXIS * (0.118 + sign * closing / 2))[::-1] / dx,
                    order=1,
                    mode="nearest",
                )
                for scene, sign in zip(truth, (1, -1))
            ]
        )
        cutouts = [
            np.where(np.isfinite(x), y, np.nan) for x, y in zip(clean, (truth, late))
        ]
        z = direct(cutouts, b)
        estimates.append((z[:, 0, :2] - z[:, 1, :2]) @ AXIS)
    return np.array(estimates)
