"""Rebuild the seven-track validation from the saved detector read blocks."""

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates
from obtain import C, bbox, headers, where
from geometry import DAY, geometry
from forecast import DIST, PHASE, RATE, REF, TURN
from imaging import derived, mad, mapping, sample, uv


def block(r, j):
    f = C / (r + f"-raw{j}.npy")
    cube = np.load(f).astype("f4")
    ph, sc = headers(r)
    # Fit each disjoint ramp group separately. Flag saturation and large jumps.
    dt = ph["TFRAME"]
    N = len(cube)
    x = np.arange(N) - (N - 1) / 2
    slope = (x @ cube.reshape(N, -1)).reshape(cube.shape[1:]) / (dt * (x @ x))
    diff = np.diff(cube, axis=0)
    bad = (
        (cube.max(0) > 57000)
        | (cube.min(0) < 1000)
        | (np.max(np.abs(diff - diff.mean(0)), axis=0) > 120)
    )
    slope[bad] = np.nan
    return slope.astype("f4")


def reduce(r):
    f = derived(r + "-reduced.npz")
    if not f.exists():
        xy, h, sc = where(r)
        x, y, X, Y = bbox(xy, sc["NAXIS1"])
        v = np.array([block(r, j) for j in range(10)])
        j = h["EXPSTART"] + (np.arange(10) + 0.5) * h["EFFINTTM"] / 10 / DAY
        np.savez_compressed(
            f, s=v, t=j, q=~np.isfinite(v), cal=sc.tostring(), ctr=xy, org=[x, y]
        )
    return dict(np.load(f))


def center_part(d, w, b, S):
    # Mask absent sectors for ring alignment.
    from scipy.ndimage import distance_transform_edt

    phi = np.arange(720) * np.pi / 360
    r = np.arange(38000, 49901, 50.0)
    M = mapping(d, w, b, S)
    off = np.zeros(2)
    A = np.column_stack([np.ones(len(phi)), uv(phi), uv(2 * phi)])
    R = sample(d, w, np.mean(b), np.mean(S, axis=0), r[None, :], phi[:, None], m=M)
    u = np.nanmedian(d["s"], axis=0)
    good = np.isfinite(u)
    yy, xx = distance_transform_edt(~good, return_distances=False, return_indices=True)
    u = u[yy, xx]
    out = []
    for k in range(3):
        z = map_coordinates(u, (R + off).transpose(2, 0, 1)[::-1], order=1, cval=np.nan)
        pair = []
        for left, right, base in [
            (40600, 43500, 42250),
            (43800, 46600, 45100),
            (46700, 49100, 47900),
        ]:
            use = (r >= left) & (r <= right)
            x = r[use]
            v = z[:, use]
            v = (
                v
                - v[:, 0, None]
                - (v[:, [-1]] - v[:, [0]]) * ((x - x[0]) / (x[-1] - x[0]))
            )
            sc = np.nanmedian(v.max(1))
            v = v.clip(0, 3 * max(0.01, sc))
            ok = v.sum(1) > max(1e-4, 3 * sc)
            if ok.sum() < 60:
                pair.append(np.full(5, np.nan))
                continue
            delta = (x - base) @ v[ok].T / v[ok].sum(1)
            coef = least_squares(
                lambda c: A[ok] @ c - delta, np.zeros(5), loss="soft_l1", f_scale=100
            ).x
            pair.append(coef)
        out.append(np.array(pair))
        add = np.nanmean(out[-1][:2, 1:3], axis=0)
        if not np.isfinite(add).all():
            raise ValueError("No ring centering")
        off += sample(
            d,
            w,
            b.mean(),
            S.mean(axis=0),
            np.linalg.norm(add),
            np.arctan2(add[1], add[0]),
            m=M,
        ) - (d["ctr"] - d["org"])
    return off, np.array(out)


def smooth(v, mask):
    def gauss(w, r):
        return gaussian_filter(w, (0, r, r))

    def filt(v, w, r):
        return gauss(v * w, r) / gauss(w, r).clip(0.05)

    # robust scale in residuals around each predicted orbit, no target input
    w = mask.astype("f4")
    v = np.where(mask, v, 0.0)
    v = v - filt(v, w, 3)
    v = filt(v, w, 0.88)
    v[gauss(w, 0.88) < 0.65] = np.nan
    return v


def export(r):
    d = reduce(r)
    return process(d, 2)


def process(d, k):
    w = WCS(fits.Header.fromstring(str(d["cal"])), fix=False)
    t = Time(d["t"], format="mjd", scale="utc").tdb.mjd
    a, b, S = geometry(k, t)
    m = mapping(d, w, b, S)
    fix, h = center_part(d, w, b, S)
    v = d["s"]
    med = np.nanmedian(v, axis=0)
    z = v - med
    rr = np.arange(54400.0, 57901.0, 175)
    phi = np.arange(1800) * np.pi / 900
    pos = sample(
        None, None, b.mean(), S.mean(axis=0), rr[:, None], phi[None, :], fix, m
    )

    def polar(v):
        return np.stack(
            [
                map_coordinates(u, pos.transpose(2, 0, 1)[::-1], order=1, cval=np.nan)
                for u in v
            ]
        )

    noise = mad(polar(z), axis=(1, 2), keepdims=True)
    v = smooth(np.clip(z / noise, -5, 5), np.isfinite(z))
    return dict(
        a=a, b=b, S=S, m=m, fix=fix, h=h, z=polar(v), t=t, rr=rr, noise=noise.ravel()
    )


def cache(r):
    f = derived(r + "-polar.npz")
    if not f.exists():
        np.savez_compressed(f, **export(r))
    return dict(np.load(f))


def index(r):
    if r.startswith("jw02739003"):
        return 3
    if r.startswith("jw02739011"):
        return 4
    if r.startswith("jw02768"):
        return 4 + int(r[7:10])
    if r.startswith("jw06379"):
        return 8
    if r.startswith("jw08975"):
        return 9
    raise ValueError(r)


def extra(r):

    d = dict(np.load(C / (r + "-short.npz")))
    k = index(r)
    w = WCS(fits.Header.fromstring(str(d["cal"])), fix=False)
    t = Time(d["t"], format="mjd", scale="utc").tdb.mjd
    a, b, S = geometry(k, t)
    m = mapping(d, w, b, S)
    v = np.where((d["q"] & ~np.uint32(4)) == 0, d["s"], np.nan)
    if min(v.shape[1:]) < 100:
        raise ValueError("partial outer sliver, no independent ring center")
    fix, h = center_part({**d, "s": v}, w, b, S)
    if np.linalg.norm(fix) > 5:
        raise ValueError(str(fix) + " failed inner ring solution")
    rr = np.arange(54400.0, 57901.0, 175)
    phi = np.arange(1800) * np.pi / 900
    pos = sample(
        None, None, b.mean(), S.mean(axis=0), rr[:, None], phi[None, :], fix, m
    )

    def polar(v):
        return np.stack(
            [
                map_coordinates(u, pos.transpose(2, 0, 1)[::-1], order=1, cval=np.nan)
                for u in v
            ]
        )

    from scipy.ndimage import gaussian_filter

    if len(v) >= 4:
        z = v - np.nanmedian(v, axis=0)
    else:
        # single-frame dithers, subtract a smooth local background from each
        wgt = np.isfinite(v)
        z = v - gaussian_filter(np.nan_to_num(v), (0, 2.6, 2.6)) / gaussian_filter(
            wgt.astype("f4"), (0, 2.6, 2.6)
        ).clip(0.1)
    noise = mad(polar(z), axis=(1, 2), keepdims=True)
    v = smooth(np.clip(z / noise, -5, 5), np.isfinite(z))
    p = fits.Header.fromstring(str(d["p"]))
    return dict(
        a=a,
        b=b,
        S=S,
        m=m,
        fix=fix,
        h=h,
        z=polar(v),
        t=t,
        rr=rr,
        noise=noise.ravel(),
        filt=p["FILTER"] if p["PUPIL"] == "CLEAR" else p["PUPIL"],
    )


def other(r):
    f = derived(r + "-aux.npz")
    if not f.exists():
        np.savez_compressed(f, **extra(r))
    return dict(np.load(f))


def apply(block, radius, speed, longitude, epoch=REF[0]):
    z = block["z"]
    # 0.2 degree samples, smooth along the rate-slice arc
    w = np.isfinite(z)
    q = gaussian_filter1d(w.astype(float), 1.3, mode="wrap")
    flux = gaussian_filter1d(np.nan_to_num(z), 1.3, mode="wrap") / q.clip(0.05)
    flux[q < 0.85] = np.nan
    mu = np.nanmedian(flux, axis=-1, keepdims=True)
    sd = mad(flux, axis=-1, keepdims=True)
    y = ((flux - mu) / sd).clip(-5, 5)
    phases = np.mod(longitude + (block["a"] - epoch) * speed, 360.0)
    # Longitude is periodic. A radial extrapolation must never wrap.
    if not block["rr"][0] <= radius <= block["rr"][-1]:
        raise ValueError(f"Radius outside evidence strip: {radius}")
    idx = (radius - block["rr"][0]) / np.diff(block["rr"])[0]
    n = z.shape[-1]
    x = np.arange(n * 2) / 2
    coords = [np.full(len(x), idx), (x[None, :] + phases[:, None] * (n / 360)) % n]
    samp = np.array(
        [
            map_coordinates(row, [coords[0], xi], order=1, mode="grid-wrap")
            for row, xi in zip(y, coords[1])
        ]
    )
    return np.stack([np.nansum(samp, axis=0), np.isfinite(samp).sum(axis=0)])


def scores(raw):
    val, count = raw
    k = count >= max(1.0, count.max() * 0.33)
    s = np.where(k, val / np.sqrt(count.clip(1)), np.nan)
    return (s - np.nanmedian(s)) / mad(s)


def std(r):
    # Full unsegmented RATEINTS, no temporal subtraction possible.
    p = cache(r)
    s = np.load(C / (r + "-slope.npz"))["v"]
    u = (np.isfinite(s)) & (s < 90) & (s > -10)
    d = np.where(u, s, 0.0)

    def filt(z, sigma):
        return gaussian_filter(z, sigma) / gaussian_filter(u.astype("f4"), sigma).clip(
            0.05
        )

    high = s - filt(d, 3)
    rr = p["rr"]
    phi = np.arange(1800) * np.pi / 900
    pos = sample(
        None,
        None,
        p["b"].mean(),
        p["S"].mean(axis=0),
        rr[:, None],
        phi[None, :],
        p["fix"],
        p["m"],
    )

    def polar(v):
        return map_coordinates(v, pos.transpose(2, 0, 1)[::-1], order=1, cval=np.nan)

    scale = mad(polar(np.where(u, high, np.nan)))
    out = filt(np.where(u, high / scale, 0).clip(-5.0, 5.0), 0.88)
    out[gaussian_filter(u.astype("f4"), 0.88) < 0.65] = np.nan
    return polar(out)


def standard(blocks, images):

    # Compare one trailed mean per detector, including both clipped ends of the field.
    def trail(b, z, n, r):
        radius = (r - b["rr"][0]) / (b["rr"][1] - b["rr"][0])
        theta = ((b["a"] - REF[0]) * n + PHASE[0]) % 360.0
        loc = (theta[:, None] + np.arange(3600)[None, :] / 10) % 360 * 5
        v = map_coordinates(
            z, [np.full(loc.shape, radius), loc], order=1, mode="grid-wrap"
        )
        v = np.nanmean(v, axis=0)
        return ((v - np.nanmedian(v)) / mad(v)).clip(-5.0, 5.0)

    def agg(a):
        return scores(np.stack([np.nansum(a, axis=0), np.isfinite(a).sum(axis=0)]))

    ans = []
    for i, n, r in zip(TURN, RATE, DIST):
        vals = np.array([trail(b, z, n, r) for b, z in zip(blocks, images)])
        y = agg(vals)
        ans.append([y[0], agg(vals[:5])[0], agg(vals[5:])[0], np.nanmax(y)])
    return np.array(ans)


def mapstack(blocks, n=2):
    # 100 km radial bins and 0.1 degree longitude bins.
    R = DIST[n]
    rate = RATE[n]
    phase = PHASE[0]
    out = []
    for g in blocks:
        b = g["z"]
        rr = g["rr"]
        x = np.arange(-50, 51) / 10
        y = np.arange(-16, 17) * 100
        ang = (((g["a"] - REF[0]) * rate + phase) % 360)[:, None] + x[None, :]
        polar = []
        for z, p in zip(b, ang):
            pos = np.meshgrid(
                (R + y - rr[0]) / (rr[1] - rr[0]), p % 360 * 5, indexing="ij"
            )
            polar.append(
                map_coordinates(z, pos, order=1, mode="grid-wrap", cval=np.nan)
            )
        out.append(np.nanmean(polar, axis=0))
    return np.array(out)


def direct(root):
    # Alternative reduction. Median of first and last 20% of disjoint
    # groups differs strongly from the primary least-squares estimator.
    f = cache(root)
    p, sc = headers(root)
    sel = []
    allr = [np.load(C / (root + f"-raw{j}.npy"), mmap_mode="r") for j in range(10)]
    size = len(allr[0])
    for j in range(10):
        a = allr[j]
        w = max(2, round(size * 0.2))
        r = (np.median(a[-w:], axis=0) - np.median(a[:w], axis=0)) / (
            (size - w) * p["TFRAME"]
        )
        r[(np.max(a, axis=0) > 55000) | (np.min(a, axis=0) < 1500)] = np.nan
        sel.append(r)
    v = np.array(sel)
    m = np.nanmedian(v, axis=0)
    res = v - m
    r = np.array([DIST[2]])
    phi = np.arange(1800) * np.pi / 900
    c = sample(
        None,
        None,
        f["b"].mean(),
        f["S"].mean(axis=0),
        r[:, None],
        phi[None, :],
        f["fix"],
        f["m"],
    )[0]
    # aperture sum with local annulus, then compare to the other azimuths
    dx, dy = np.mgrid[-4:5, -4:5].reshape(2, -1)
    d = np.array([dx, dy]).T
    u = np.rint(c).astype(int)
    x, y = (u[:, None, :] + d).transpose(2, 0, 1)
    rho = np.linalg.norm(u[:, None, :] + d - c[:, None, :], axis=2)
    ok = (x >= 0) & (x < v.shape[2]) & (y >= 0) & (y < v.shape[1])
    val = res[:, y.clip(0, v.shape[1] - 1), x.clip(0, v.shape[2] - 1)]
    val = np.where(ok, val, np.nan)
    inside = rho <= 2.2
    far = (rho >= 3) & (rho <= 4.4)
    out = np.nanmean(np.where(inside, val, np.nan), axis=-1) - np.nanmedian(
        np.where(far, val, np.nan), axis=-1
    )
    out[
        ((np.isfinite(val) & inside).sum(-1) < 12)
        | ((np.isfinite(val) & far).sum(-1) < 22)
    ] = np.nan
    scale = mad(out, axis=1, keepdims=True)
    return (out / scale).clip(-4.0, 4.0)


def replay(a, em):
    x = np.arange(3600) / 10.0
    theta = (em - REF[0]) * RATE[2] + PHASE[0]
    h = np.array(
        [
            [
                np.interp((row + x) % 360, np.arange(1800) / 5.0, s, period=360)
                for s, row in zip(v, p)
            ]
            for v, p in zip(a, theta)
        ]
    )
    ans = []
    for b in [h, h[:5], h[5:]]:
        y = scores((np.nansum(b, axis=(0, 1)), np.isfinite(b).sum((0, 1))))
        ans.append([y[0], np.nanmax(y), np.nanargmax(y) / 10, np.nanmax(y[50:-50])])
    return np.array(ans)
