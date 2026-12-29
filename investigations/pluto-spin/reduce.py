"""Positions from Pluto alone, then photometry at predicted relative offsets."""

from obtain import *
import warnings
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares

warnings.simplefilter("ignore", FITSFixedWarning)


def stamp(a, p, r):
    x, y = np.rint(p).astype(int)
    if min(x, y, a.shape[1] - x - 1, a.shape[0] - y - 1) < r:
        raise ValueError("edge")
    return a[y - r : y + r + 1, x - r : x + r + 1], np.array([x, y])


def center(a, p, primary=True):
    # Saturated core and charge bleeding along detector columns. Minimize
    # differences across the image using unbled left and right wings only.
    r = 72 if primary else 11
    q, u = stamp(a, p, r)
    q = np.maximum(q, 1.0)

    y, x = np.unravel_index(
        gaussian_filter(np.minimum(q, 6e4), 2.8 if primary else 0.8).argmax(), q.shape
    )
    start = np.array([x, y], float)
    if not primary:
        start = np.array(p) - u + r
    x, y = start
    width = 5 if primary else 3
    # Sample an annular sector across each wing.
    yy, xx = np.mgrid[-width - 1 : width + 2, width - 1 : width + 4]

    def res(d):
        f = lambda s: map_coordinates(
            q, [y + d[1] + s * yy, x + d[0] + s * xx], order=1, mode="nearest"
        )
        return np.log(f(1) / f(-1)).ravel()

    sol = least_squares(res, [0.0, 0.0], bounds=(-3, 3), loss="soft_l1", f_scale=0.2)
    return u - r + start + sol.x


def locate(hd, vec):
    a = hd["SCI"].data
    w = WCS(hd["SCI"].header, hd)
    h = hd[0].header
    xy = np.array(w.all_world2pix(h["RA_TARG"], h["DEC_TARG"], 0))
    pl = center(a, xy)
    sky = np.array(w.all_pix2world(*pl, 0))
    pos = w.all_world2pix(
        sky + vec[10:16].reshape(3, 2) / [3600 * np.cos(np.deg2rad(sky[1])), 3600], 0
    )
    char = center(a, pos[0], False)
    return pl, pos, char - pos[0], pl - xy


def centroid(q, p):
    y, x = np.indices(q.shape)
    xy = np.array(p)
    for i in range(6):
        d = (x - xy[0]) ** 2 + (y - xy[1]) ** 2
        w = np.exp(-d / 3) * np.clip(q, -100, 1600)
        den = max(2.0, w.sum())
        step = np.array([((v - xy[j]) * w).sum() / den for j, v in enumerate([x, y])])
        xy = np.clip(xy + np.clip(step * 1.5, -1.0, 1.0), p - 3, p + 3)
    return xy


def point(a, p):
    r = 11
    q, u = stamp(a, p, r)
    cen = p - u + r
    y, x = np.indices(q.shape)
    z = np.hypot(x - cen[0], y - cen[1])
    sky = (z >= 5) & (z < 9) & np.isfinite(q)
    X = np.column_stack([np.ones(x.size), x.ravel() - r, y.ravel() - r])
    for i in range(3):
        A = X[sky.ravel()]
        coeff = np.linalg.lstsq(A, q[sky], rcond=None)[0]
        sub = q - (X @ coeff).reshape(q.shape)
        if not np.isfinite(sub).all():
            assert np.isfinite(q[z < 4]).all()
            sub = np.where(
                np.isfinite(sub), sub, 0.0
            )  # uncovered edge outside the aperture
        sd = 1.4826 * np.median(abs(sub[sky])) + 1
        sky &= abs(sub) < 3.5 * sd
    c = centroid(sub, cen)
    d = np.hypot(x - c[0], y - c[1])

    def aper(rad):
        return np.sum(sub * np.clip(rad + 0.5 - d, 0, 1))

    f = aper(2.6)
    return np.r_[c - cen, f, aper(1.4), aper(3.7), np.max(sub[d <= 2]), sd, coeff[0]]


# Empirical F350LP radial profile of low-background 2015 images at 1/4-pixel spacing.
R = np.arange(0.125, 5, 0.25)
PROFILE = np.array(
    [
        0.2116,
        0.1901,
        0.15,
        0.1172,
        0.075,
        0.0509,
        0.0336,
        0.0234,
        0.0182,
        0.014,
        0.0115,
        0.0092,
        0.007,
        0.0043,
        0.0033,
        0.0023,
        0.0015,
        0.0009,
        0.0005,
        0.0003,
    ]
)
Y, X = np.mgrid[-7:8, -7:8]
DESIGN = np.stack([np.ones_like(X), X, Y, X**2, Y**2, X * Y], axis=-1)


def phot(patch, offset):
    d = np.hypot(X - offset[0], Y - offset[1])
    ps = np.interp(d, R, PROFILE, right=0)
    take = d <= 5.9
    yy = patch[take]
    cols = np.column_stack([ps[take], DESIGN[take]])
    sky = np.median(yy)
    floor = max(5.0, np.sqrt(max(0, sky) + 10))
    m = np.ones(len(yy), bool)
    for _ in range(4):
        f = np.linalg.lstsq(cols[m], yy[m], rcond=None)[0]
        res = yy - cols @ f
        s = max(1.4826 * np.median(abs(res)), floor)
        m = abs(res) < 4 * np.sqrt(s * s + np.maximum(0, f[0]) * cols[:, 0])
    # An aperture at the same position, background measured in an outer annulus.
    v = np.clip(2.4 - d, 0, 1)
    bg = patch[(d >= 4) & (d < 6)]
    ap = np.sum(v * (patch - np.median(bg))) / (v * ps).sum()
    return np.r_[f[0], ap, s, int(np.sum((~m) & (cols[:, 0] > 0.035))), floor]


def sector(a, p):
    patch, xy = stamp(a, p, 7)
    return phot(patch, p - xy)


def snapshot(row, vec):
    with fits.open(image(row), memmap=False) as h:
        a = h["SCI"].data
        dq = h["DQ"].data
        hd = h["SCI"].header
        pl, pos, cc, shift = locate(h, vec)
        out = [float(row["seconds"]), hd["PHOTFLAM"] * 1e20, *pl, *shift, *cc]
        for i, p in enumerate(pos[1:]):
            v = point(a, p)
            q = p + v[:2]
            bits, xy = stamp(dq, q, 7)
            flag = np.bitwise_or.reduce(
                bits[np.hypot(X - q[0] + xy[0], Y - q[1] + xy[1]) <= 1.5]
            )
            out.extend(
                [
                    *v[:2],
                    v[6],
                    int(flag),
                    *sector(a, q),
                    sector(a, p + [0.15, 0.2])[0],
                    np.linalg.norm(p - pl),
                    np.linalg.norm(p - pos[0]),
                ]
            )
        return np.array(out)


def reduce(pid):
    geo = geometry(pid)
    rows = []
    for r in list_of([pid]):
        rows.append(np.r_[geo[r["root"]], snapshot(r, geo[r["root"]])])
    m = np.vstack(rows)
    np.save(C / f"stats{pid}.npy", m)
    return m


"""Translate real 2015 satellite profiles to independent halo locations."""


def donors(ep):
    # Isolated Hydra cores. The outer annulus subtracts local sky, noise included.
    lib = []
    for r in list_of([13667])[::6]:
        with fits.open(image(r), memmap=False) as h:
            a = h["SCI"].data
            v = ep[r["root"]]
            pl, pos, cc, shift = locate(h, v)
            p = pos[2]
            z = point(a, p)
            if z[6] > 13 or np.hypot(*z[:2]) > 0.48:
                continue
            cen = p + z[:2]
            patch, u = stamp(a, cen, 7)
            mask = np.hypot(X - (cen - u)[0], Y - (cen - u)[1])
            core = (patch - np.median(patch[(mask >= 5) & (mask < 7)])) * np.clip(
                5.0 - mask, 0.0, 1.0
            )
            if core.max() > 1100 or np.max(core[mask > 3]) > 130:
                continue
            lib.append((core / core.sum(), cen - u, r["root"]))
    return lib


def artificial(a, pl, pos, m, flux, rng, donor):
    core, phase, _ = donor
    rows = []
    # Offset azimuth at the real radial distance. Preserve detector column artifacts.
    for angle in np.arange(15, 360, 15):
        u = np.deg2rad(angle)
        d = pos[m + 1] - pl
        p = pl + np.array([[np.cos(u), -np.sin(u)], [np.sin(u), np.cos(u)]]) @ d
        if min(np.linalg.norm(pos - p, axis=1)) < 12 or np.linalg.norm(pos[0] - p) < 16:
            continue
        q, xy = stamp(a, p, 7)
        offset = phase + rng.normal(0, 0.08, 2)
        s = phot(q + flux * core, offset)
        raw = phot(q, offset)
        rows.append([angle, s[0] / flux, s[1] / flux, s[2] / s[4], s[3], raw[0] / flux])
    return np.array(rows)


def recover(i):
    ep = geometry(13667)
    lib = donors(ep)
    rng = np.random.default_rng(7819 + i)
    geo = geometry(i)
    out = []
    for j, r in enumerate(list_of([i])):
        with fits.open(image(r), memmap=False) as h:
            g = geo[r["root"]]
            a = h["SCI"].data
            pl, pos, cc, shift = locate(h, g)
            for m in range(2):
                donor = lib[rng.integers(len(lib))]
                while donor[2] == r["root"]:
                    donor = lib[rng.integers(len(lib))]
                flux = (18 + 5 * m) * float(r["seconds"]) * (1000 / (g[1] * g[2])) ** 2
                z = artificial(a, pl, pos, m, flux, rng, donor)
                out.extend(np.column_stack([np.full(len(z), j), np.full(len(z), m), z]))
    np.save(C / f"recover{i}.npy", np.array(out))


def photo(a, c):
    patch, c0 = stamp(a, c, 10)
    y, x = np.mgrid[-10:11, -10:11]
    u, v = x - c[0] + c0[0], y - c[1] + c0[1]
    d = np.hypot(u, v)
    b = (d >= 4.5) & (d <= 8.5)
    X = np.stack([u * 0 + 1, u, v, u**2, u * v, v**2], axis=-1)
    for _ in range(4):
        f = np.linalg.lstsq(X[b], patch[b], rcond=None)[0]
        sky = X @ f
        res = patch - sky
        dev = np.median(abs(res[b])) * 1.4826 + 1.0
        b &= abs(res) < 3.5 * dev

    def ap(rad):
        mask = np.clip(rad + 0.5 - d, 0, 1)
        return np.sum(mask * res)

    return np.r_[ap(1.5), ap(2.6), ap(3.6), ap(4.4), dev]


def redo(i):
    z = np.load(C / f"stats{i}.npy")
    out = []
    for row, v in zip(list_of([i]), z, strict=True):
        with fits.open(image(row), memmap=False) as h:
            a = h["SCI"].data
            pl, pos, cc, shift = locate(h, v[:17])
            vals = []
            for m, p in enumerate(pos[1:]):
                j = 25 + 12 * m
                vals.append(photo(a, p + v[j : j + 2]))
            out.append(vals)
    np.save(C / f"ap{i}.npy", np.array(out))


def paneldata():
    from spin import valid

    pid = 15261
    z = np.load(C / f"stats{pid}.npy")
    out = {}
    rows = list_of([pid])
    for k in (1, 2):
        stack = []
        mini = []
        for n in np.flatnonzero((z[:, 16] == k) & valid(z, 25)):
            v = z[n]
            with fits.open(image(rows[n]), memmap=False) as h:
                a = h["SCI"].data
                w = WCS(h["SCI"].header, h)
                pl, pos, _, _ = locate(h, v[:17])
                sky = w.all_pix2world(pl[None, :], 0)[0]
                y, x = np.mgrid[-85:86, -90:91]
                px = w.all_world2pix(
                    sky
                    + np.stack([-x.ravel(), y.ravel()], axis=-1)
                    * 0.04
                    / [3600 * np.cos(np.deg2rad(sky[1])), 3600],
                    0,
                )
                vals = (
                    map_coordinates(
                        a, px[:, ::-1].T, order=1, mode="constant", cval=np.nan
                    ).reshape(x.shape)
                    / v[17]
                )
                stack.append(vals)
                yy, xx = np.mgrid[-7:8, -7:8]
                pc = pos[1] + v[25:27]
                local = map_coordinates(a, [pc[1] + yy, pc[0] + xx], order=1) / v[17]
                outb = np.hypot(xx, yy) > 4
                bg = np.median(local[outb])
                mini.append(local - bg)
        out[f"field{k}"] = np.nanmedian(stack, 0).astype(np.float32)
        out[f"zoom{k}"] = np.median(mini, 0).astype(np.float32)
        out[f"labels{k}"] = np.r_[v[0], v[10:16], v[1]]
    return out


def main(ids):
    batch(ids)
    for pid in ids:
        print("WFC3", pid, flush=True)
        reduce(pid)
        recover(pid)
        redo(pid)
