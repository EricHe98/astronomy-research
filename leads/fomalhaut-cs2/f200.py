"""Independent F200W checks with different pointings and optics."""

import numpy as np
from scipy.ndimage import map_coordinates

from differential import solve
from stis import blur
from webb import C, calh, chunk, fom


def filename(j, k):
    if j <= 8:
        name = f"jw03925{j:03}001_03103_00001_nrca2_cal"
    else:
        seq = "03101" if j == 9 else "02101"
        name = f"jw05557{j - 8:03}001_{seq}_{k:05}_nrcb4_cal"
    return name


def product(j, k):
    name = filename(j, k)
    w, t, off = calh(name)
    a = (
        np.frombuffer(chunk(name, off, 2048 * 2048 * 4), dtype=">f4")
        .reshape(2048, 2048)
        .astype(float)
    )
    return a, w, t


def tile(j):
    path = C / f"f2-{j}.npz"
    if not path.exists():
        base = np.array([0, 1600] if j > 8 else [1240, 1240])
        a0 = []
        p = []
        m = []
        g = []
        for k in range(1, 6 if j > 8 else 2):
            a, w, t = product(j, k)
            at = -9601.0 if j < 5 or j > 8 else -9600.0
            de = 8543.0 if j > 8 else (8538.0 if j < 5 else 8615.0)
            pos = w.all_world2pix(
                fom(t)
                + ([at, de] + np.array([[0, 0], [100, 0], [0, 100]]))
                / [0.869, 1]
                / 3600000,
                0,
            )
            if j == 10:
                # DR3 6606098376322759040 to 2024 Oct 31
                x, y = w.all_world2pix([[344.399202526, -29.633438745]], 0)[0]
                i, l = np.mgrid[-10:11, -10:11]
                ref = a[round(y) + i, round(x) + l]
                ref = np.nan_to_num(ref - np.nanmedian(ref))
                yy, xx = np.unravel_index(ref.argmax(), ref.shape)
                u, v = xx - 10, yy - 10
                for _ in range(7):
                    wt = ref * np.exp(-((i - v) ** 2 + (l - u) ** 2) / (2 * 1.25**2))
                    u, v = (l * wt).sum() / wt.sum(), (i * wt).sum() / wt.sum()
                g.append([u + round(x) - x, v + round(y) - y])
            m.append((pos[1:] - pos[0]).T / 100)
            a0.append(a[base[1] :, base[0] : base[0] + 808])
            p.append(pos[0] - base)
        np.savez(path, a=a0, p=p, m=m, g=g)
    with np.load(path) as f:
        return [f[k] for k in ("a", "p", "m", "g")]


def medf(j):
    a, p, m, _g = tile(j)
    return a, p + [0.85, 0.47], m.mean(0)


def xdet(j):
    a, p, m = medf(j)
    b, r, _ = medf(19 - j)
    yy, xx = np.mgrid[-86:17, -147:148]
    ix = np.rint(p).astype(int)
    u, v = np.mgrid[-3:4, -3:4]
    cols = []
    for h in [a, b]:
        for d, (x, y) in zip(h, ix):
            cols.append(
                np.lib.stride_tricks.sliding_window_view(d - blur(d, 4), (7, 7))[
                    y + yy - 3, x + xx - 3
                ]
            )
    X = np.stack(cols, axis=2).reshape(xx.size, -1)
    miss = ~np.isfinite(X)
    X[miss] = 0
    dist = r.mean(0) - p.mean(0)
    use = (np.hypot(xx, yy) > 15) & (np.hypot(xx - dist[0], yy - dist[1]) > 15)
    rms = np.mean(X**2, axis=1) ** 0.5
    ok = use.ravel() & (miss.sum(1) == 0) & (rms < np.median(rms) * 2)
    dx, dy = (p - ix).T
    rr = (u - dy[:, None, None]) ** 2 + (v - dx[:, None, None]) ** 2
    f = (
        (np.exp(-0.5 * rr) - np.exp(-0.5 * rr / 17) / 17) / 2 / np.pi / 0.02222
    ).ravel()
    z = solve(X, ok, miss, np.r_[f, f * 0.0]).reshape(xx.shape)
    err = np.nanmedian(abs(z)) / 0.6745
    loc = np.sqrt(blur(np.clip(z, -4 * err, 4 * err) ** 2, 12))
    return z, loc, m


def coron(j):
    _a, p, m, _ = tile(j)
    ref = [1, 2, 3, 4] if j < 5 else [5, 6, 7, 8]
    yy, xx = np.mgrid[-115:116, -155:156]
    x, y = np.rint(p[0]).astype(int)
    dx, dy = p[0] - [x, y]
    col = []
    for i in [j] + [l for l in ref if l != j and (l % 2 != j % 2)]:
        b = tile(i)[0][0]
        res = b - blur(b, 4)
        col.append(
            np.lib.stride_tricks.sliding_window_view(res, (7, 7))[
                y + yy - 3, x + xx - 3
            ]
        )
    X = np.stack(col, axis=2).reshape(xx.size, -1)
    miss = ~np.isfinite(X)
    X[miss] = 0
    rms = np.mean(X**2, axis=1) ** 0.5
    ok = (
        (np.hypot(xx, yy).ravel() > 22)
        & (miss.sum(1) == 0)
        & (rms < np.median(rms) * 1.75)
    )
    u, v = np.mgrid[-3:4, -3:4]
    rr = (u - dy) ** 2 + (v - dx) ** 2
    s = 1.12
    f = (
        (
            np.exp(-0.5 * rr / s**2) / s**2
            - np.exp(-0.5 * rr / (16 + s**2)) / (16 + s**2)
        )
        / 2
        / np.pi
        / 0.02222
    ).ravel()
    z = solve(X, ok, miss, np.r_[f, f * 0, f * 0]).reshape(xx.shape)
    err = np.nanmedian(abs(z)) / 0.6745
    loc = np.sqrt(blur(np.clip(z, -4 * err, 4 * err) ** 2, 12))

    return z, loc, m.mean(0)


def checks():
    # Average within orientation, then combine the two orientations.
    for j0 in (1, 5, 9):
        out = []
        probes = []
        y, x = np.mgrid[-100:101, -120:121]
        for j in range(j0, j0 + (2 if j0 == 9 else 4)):
            z, e, m = coron(j) if j0 != 9 else xdet(j)
            i, l = (115, 155) if j0 != 9 else (86, 147)
            d = m @ np.stack([x * 30, y * 30]).reshape(2, -1)
            q = map_coordinates(
                z / e, [i + d[1], l + d[0]], order=1, cval=np.nan
            ).reshape(x.shape)
            out.append(q)
            probes.append([z[i, l], e[i, l]])
        a = np.array(out)
        a = np.stack([a[::2].mean(0), a[1::2].mean(0)])
        i, l = np.where(x * x + y * y <= 25)
        r, s = np.mgrid[6:195:11, 6:235:11]
        use = (r - 100) ** 2 + (s - 120) ** 2 >= 18**2
        tab = a[:, i[:, None] + r[use] - 100, l[:, None] + s[use] - 120]
        null = tab.mean(0).max(0)
        null = null[np.isfinite(null)]
        score = a[:, i, l].mean(0)
        k = np.nanargmax(score)
        yield {
            "program": 3925 if j0 < 9 else 5557,
            "visit": j0 if j0 < 9 else 1,
            "flux": probes,
            "fixed": a[:, 100, 120],
            "dxy": [30 * (l[k] - 120), 30 * (i[k] - 100)],
            "best": a[:, i[k], l[k]],
            "exceed": (null >= score[k]).sum(),
            "total": len(null),
        }
