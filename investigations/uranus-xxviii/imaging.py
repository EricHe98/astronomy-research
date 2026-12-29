"""Training images. Map the WCS in the ring plane, remove the fixed background,
and project each short integration onto a bank of moving tracks."""

import numpy as np
from astropy.time import Time
from astropy.io import fits
from astropy.wcs import WCS
from obtain import C, roots

DER = C / "derived"


def derived(name):
    DER.mkdir(parents=True, exist_ok=True)
    return DER / name


from geometry import geometry, DAY, RAD
from scipy.ndimage import map_coordinates, median_filter, gaussian_filter
from scipy.optimize import least_squares


def load(root):
    n = 0 if root.startswith("jw06379") else 1
    with np.load(C / (root + ".npz")) as source:
        d = dict(source)
    sc = fits.Header.fromstring(str(d["cal"]))
    w = WCS(sc, fix=False)
    xy = d["ctr"] - d["org"]
    t = Time(d["t"][:, 1], scale="utc", format="mjd").tdb.mjd
    a, b, S = geometry(n, t)
    wt = np.linalg.inv(w.pixel_scale_matrix * 3600)
    return d, w, xy, t, a, b, S, wt


def predict(w, sc, off, org):
    ra, dec = sc["MT_RA"], sc["MT_DEC"]
    return (
        np.array(
            w.all_world2pix(
                ra + off[..., 0] / 3600 / np.cos(np.deg2rad(dec)),
                dec + off[..., 1] / 3600,
                0,
            )
        ).T
        - org
    )


from scipy.ndimage import gaussian_filter1d


def uv(theta):
    return np.stack([np.cos(theta), np.sin(theta)], axis=-1)


def mapping(d, w, b, S):
    # Fit local SIP inverse on the field to avoid a full WCS call per voxel
    sc = fits.Header.fromstring(str(d["cal"]))
    r = np.arange(-10.0, 10.01, 0.8)
    o = np.stack(np.meshgrid(r, r), axis=-1).reshape(-1, 2)
    m = np.linalg.lstsq(polys(o), predict(w, sc, o, d["org"]), rcond=None)[0]
    return m


def polys(o):
    x, y = (o / 10).T
    return np.column_stack([x**i * y**j for i in range(5) for j in range(5 - i)])


def sample(d, w, b, S, r, phi, fix=np.zeros(2), m=None):
    if m is None:
        m = mapping(d, w, b, S)
    xy = (uv(phi) @ S.T) * (r * RAD / b)[..., None]
    return (polys(xy.reshape(-1, 2)) @ m + fix).reshape(*xy.shape)


def center(d, w, b, S):
    # Find alpha-beta and the inner ridge centroids. The ensemble mean radial profile
    # sets the zero point, not a modeled ratio of ring brightnesses.
    phi = np.arange(360) * np.pi / 180
    r = np.arange(38000, 49901, 50.0)
    M = mapping(d, w, b, S)
    out = []
    off = np.zeros(2)
    A = np.column_stack([np.ones(len(phi)), uv(phi), uv(2 * phi)])
    R = sample(d, w, b.mean(), S.mean(axis=0), r[None, :], phi[:, None], m=M)
    u = np.nanmedian(np.where((d["q"] & 1) == 0, d["s"], np.nan), axis=0)
    # Fill any isolated holes before interpolation.
    u = np.where(np.isfinite(u), u, median_filter(np.nan_to_num(u), 3))
    for k in range(2):
        z = map_coordinates(u, (R + off).transpose(2, 0, 1)[::-1], order=1)
        # Composite alpha-beta and inner rings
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
            v = v.clip(0, 30)
            y = (x - base) @ v.T / v.sum(1).clip(0.1)
            coef = least_squares(
                lambda c: A @ c - y, np.zeros(5), loss="soft_l1", f_scale=100
            ).x
            pair.append(coef)
        out.append(np.array(pair))
        add = np.mean(out[-1][:2, 1:3], axis=0)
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


from scipy.signal import find_peaks


def motion(rad):
    # nominal equatorial circular motion with leading Uranian oblateness
    return (
        np.sqrt(5793950.61 / rad**3 * (1 + 1.5 * 0.00334 * (25559.0 / rad) ** 2))
        * DAY
        * 180
        / np.pi
    )


RB = [49751.7, 53763.0, 59166.0]


def mad(a, axis=None, keepdims=False):
    return (
        np.nanmedian(
            abs(a - np.nanmedian(a, axis=axis, keepdims=True)),
            axis=axis,
            keepdims=keepdims,
        )
        * 1.4826
    )


def prepare(i):
    root = roots[i]
    d, w, xy, t, a, b, S, wt = load(root)
    fix, h = center(d, w, b, S)
    m = mapping(d, w, b, S)
    raw = np.where((d["q"] & ~np.uint32(4)) == 0, d["s"], np.nan)
    med = np.nanmedian(raw, axis=0)
    r = raw - med
    # Remove lines, gradients and anomalous values
    noise = (0.13**2 + 0.003 * np.maximum(0, med)) ** 0.5
    value = (r / noise).clip(-4, 4)
    ok = np.isfinite(value)

    def sm(z, sigma):
        return gaussian_filter(z, (0, sigma, sigma))

    r = np.nan_to_num(value)
    local = r - sm(r, 3) / sm(ok.astype("f4"), 3).clip(0.1)
    G = sm(local * ok, 0.85) / sm(ok.astype("f4"), 0.85).clip(0.3)
    return dict(root=root, xy=xy, t=t, a=a, b=b, S=S, m=m, fix=fix, h=h, G=G)


def getready(i):
    out = derived(f"frame{i}.npz")
    if not out.exists():
        np.savez_compressed(out, **prepare(i))
    return dict(np.load(out))


def scan_one(g, rads, N=1800):
    # evaluate in 0.20-degree bins, spacing 0.4–0.5 detector pixel
    theta = np.arange(N) * 2 * np.pi / N
    pos = sample(
        None,
        None,
        g["b"].mean(),
        g["S"].mean(axis=0),
        np.array(rads)[:, None],
        theta[None, :],
        g["fix"],
        g["m"],
    )
    v = np.stack(
        [
            map_coordinates(frame, pos.transpose(2, 0, 1)[::-1], order=1)
            for frame in g["G"]
        ]
    )
    return v


def rotate(v, shift):
    return np.array(
        [
            np.roll(row, -int(np.rint(s * v.shape[-1] / 360)), axis=-1)
            for row, s in zip(v, shift)
        ]
    )


def summary(z):
    mid = len(z) // 2
    a = z.mean(axis=0)
    out = []
    for y in [a, z[:mid].mean(axis=0), z[mid:].mean(axis=0)]:
        out.append((y - np.median(y)) / mad(y))
    s, b, c = out
    k = np.argsort(-s)
    k0 = np.unravel_index(s.argmax(), s.shape)
    return [k0[0], 360 * k0[1] / a.shape[1], s[k0], b[k0], c[k0], a[k0]]


def blind(group, rb=RB):
    frames = [getready(i) for i in (range(10) if group == 0 else range(10, 16))]
    t = np.concatenate([g["a"] for g in frames])
    t0 = t.mean()
    dr = np.arange(-4, 5) * 200.0
    grid = (np.array(rb)[:, None] + dr[None, :]).ravel()
    f = np.concatenate([scan_one(g, grid) for g in frames])
    print("t0", t0)
    for j, r in enumerate(rb):
        raw = f[:, j * len(dr) : (j + 1) * len(dr)]
        n = motion(r)
        smear = gaussian_filter1d(raw, 2.6, axis=-1, mode="wrap")
        v = rotate(smear, (t - t0) * n)
        print(
            "r,n",
            r,
            round(n, 4),
            "all",
            np.round(summary(v), 3),
            "halves",
            np.round(summary(v[: len(t) // 2]), 2),
            np.round(summary(v[len(t) // 2 :]), 2),
        )
        p = v[:, 4].mean(0)
        peaks = find_peaks(np.tile(p, 3), distance=14)[0]
        peaks = peaks[(peaks >= 1800) & (peaks < 3600)] - 1800
        peaks = peaks[np.argsort(-p[peaks])[:6]]
        print("peaks", peaks / 5, np.round((p[peaks] - np.median(p)) / mad(p), 1))
        print("retro", np.round(summary(rotate(smear, -(t - t0) * n)), 2))


PEAKS = np.array([[352.0, 293.2, 266.6], [291.0, 196.2, 201.4]])
EPOCH = np.array([60708.06806214727, 60955.26506197444])

AREA = 56250.0
NTR = 36


# First phase is arbitrary. Keep injections 10 deg apart, >20 pixels at 4".
def plant(g, r, rate, t0):
    d = np.load(C / (str(g["root"]) + ".npz"))
    a = g["a"]
    deg = rate * (a - t0)
    ang = deg[:, None] + np.arange(NTR) * 360 / NTR + 0.4
    levels = np.array([0.0, 0.02, 0.05, 0.10])
    # Alternate levels at each azimuth, saving all four versions separately
    cube = np.zeros_like(d["s"])
    y, x = np.mgrid[-6:7, -6:7]
    for j, (tt, ph) in enumerate(zip(a, ang)):
        ts = np.linspace(-0.5, 0.5, 15)
        hd = np.deg2rad(ph[:, None] + ts[None, :] * rate * 204 / DAY)
        p = sample(None, None, g["b"][j], g["S"][j], np.array(r), hd, g["fix"], g["m"])
        ixy = np.rint(p[:, 7]).astype(int)
        for (ix, iy), points in zip(ixy, p):
            r2 = (ix + x[..., None] - points[:, 0]) ** 2 + (
                iy + y[..., None] - points[:, 1]
            ) ** 2
            kernel = (
                0.8 / 0.78**2 * np.exp(-r2 / (2 * 0.78**2))
                + 0.2 / 1.8**2 * np.exp(-r2 / (2 * 1.8**2))
            ) @ (1 - 4 * ts**2)
            cube[j, iy + y, ix + x] += kernel / kernel.sum()
    raw = np.where((d["q"] & ~np.uint32(4)) == 0, d["s"], np.nan)

    def sm(z, sigma):
        return gaussian_filter(z, (0, sigma, sigma))

    samples = []
    for f in levels:
        v = raw + cube * (26 * f)
        med = np.nanmedian(v, axis=0)
        res = v - med
        noise = (0.13**2 + 0.003 * np.maximum(0, med)) ** 0.5
        value = (res / noise).clip(-4, 4)
        ok = np.isfinite(value)
        v = np.nan_to_num(value)
        v = v - sm(v, 3) / sm(ok.astype("f4"), 3).clip(0.1)
        G = sm(v * ok, 0.85) / sm(ok.astype("f4"), 0.85).clip(0.3)
        vals = scan_one({**g, "G": G}, [r], 1800)[:, 0]
        vals = gaussian_filter1d(vals, 2.6, axis=-1, mode="wrap")
        samples.append(rotate(vals, deg))
    return np.array(samples)


def injections(n):
    r0 = AREA
    units = range(10) if n == 0 else range(10, 16)
    # planted, move with the design rate
    vals = np.concatenate(
        [plant(getready(i), r0, 896, EPOCH[n]) for i in units], axis=1
    )
    np.savez_compressed(derived(f"inject{n}.npz"), cube=vals)
    assess(vals)


def assess(vals):
    ix = np.arange(36) * 50 + 2
    for z in vals:
        full = z.mean(axis=0)
        s = (full - np.median(vals[0].mean(axis=0))) / mad(vals[0].mean(axis=0))
        q = np.logical_and.reduce(
            [
                s[ix] >= 5,
                z[: len(z) // 2, ix].mean(axis=0) > 0,
                z[len(z) // 2 :, ix].mean(axis=0) > 0,
            ]
        )
        print(
            np.round(np.percentile(s[ix], [0, 16, 50, 84, 100]), 1),
            q.sum(),
            len(q),
            flush=True,
        )


def levels(n, r0=56150.0):
    units = range(10) if n == 0 else range(10, 16)
    frames = [getready(i) for i in units]
    t = np.concatenate([g["a"] for g in frames])
    dr = np.arange(-8, 9) * 150.0
    v = np.concatenate([scan_one(g, r0 + dr) for g in frames])
    v = gaussian_filter1d(v, 2.6, axis=-1, mode="wrap")
    return v, t, dr


CAND = [57.4, 71.8]


def cutgrid(g, n, speed=896.0, L=None, r=56150.0, dx=100.0, num=42):
    # a unit pixel in x is 100 km in arc length and y is outward
    if L is None:
        L = CAND[n]
    lat, lon = np.mgrid[-num : num + 1, -num : num + 1] * dx
    phi = np.deg2rad(L + speed * (g["a"] - EPOCH[n]))
    return np.array(
        [
            sample(None, None, bb, ss, r + lat, p + lon / r, g["fix"], g["m"])
            for p, bb, ss in zip(phi, g["b"], g["S"])
        ]
    )


def values(k):
    g = getready(k)
    pos = cutgrid(g, k // 10)

    def stack(v):
        return np.array(
            [
                map_coordinates(f, c.transpose(2, 0, 1)[::-1], order=1)
                for f, c in zip(v, pos)
            ]
        )

    d = np.load(C / (roots[k] + ".npz"))
    raw = np.where((d["q"] & ~np.uint32(4)) == 0, d["s"], np.nan)
    med = np.nanmedian(raw, axis=0)
    r = raw - med

    def gauss(w):
        return gaussian_filter(w, (0, 0.9, 0.9))

    fine = np.nan_to_num(r).clip(-2.0, 2.0)
    q = np.isfinite(raw)
    fine = gauss(fine) / gauss(q.astype("f4")).clip(0.5)
    return np.stack([stack(g["G"]), stack(fine), stack((d["q"] == 0).astype("f4"))])


def extract():
    for k in range(16):
        f = derived(f"stack{k}.npz")
        if not f.exists():
            np.savez_compressed(f, z=values(k))


def loadst(k):
    return np.load(derived(f"stack{k}.npz"))["z"]


if __name__ == "__main__":
    for k in range(2):
        blind(k)
        injections(k)
    extract()
