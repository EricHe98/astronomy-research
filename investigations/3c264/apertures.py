"""Paired field photometry and aperture response to a brighter, moving shock."""

import numpy as np
from measure import local, net, coords, PA, prepare
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree


def surroundings(uri, key):
    from obtain import section

    im, c, mat, h = section(uri, width=28.0)
    im, c, mat, s = prepare((im, c, mat, h), key)
    pix = np.sqrt(-np.linalg.det(mat))
    # Detect in each field by high-pass response, with common physical sizes.
    b = gaussian_filter(im, 0.05 / pix) - gaussian_filter(im, 0.15 / pix)
    y, x = np.indices(b.shape)
    dist = np.hypot(x - c[0], y - c[1]) * pix
    rms = 1.48 * np.median(np.abs(b[(dist > 6) & (dist < 25)]))
    keep = (
        (dist > 3)
        & (dist < 24)
        & (b == maximum_filter(b, 11))
        & (b > max(8 * rms, 0.0007))
    )
    iy, ix = np.where(keep)
    pos = np.c_[ix, iy]

    def estimate(pt):
        u, v = pt
        m = int(0.45 / pix) + 2
        a = im[v - m : v + m + 1, u - m : u + m + 1]
        y, x = np.mgrid[-m : m + 1, -m : m + 1]
        r = pix * np.hypot(x, y)
        off = a[(r > 0.31) & (r < 0.44)]
        z = a - np.median(off)
        weights = np.maximum(z, 0) * (r < 0.095)
        center = np.array([(weights * x).sum(), (weights * y).sum()]) / weights.sum()
        dr = np.hypot(x - center[0], y - center[1])
        return [
            *((pt + center - c) @ mat.T),
            *(
                (z * np.clip(radius / pix + 0.5 - dr, 0, 1)).sum()
                for radius in (0.1625, 0.245)
            ),
        ]

    return np.array([estimate(p) for p in pos]).reshape(-1, 4)


def match(a, b):
    if min(len(a), len(b)) == 0:
        return np.empty((0, 6))
    v, j = cKDTree(b[:, :2]).query(a[:, :2])
    k = (v < 0.08) & (a[:, 2] > 0) & (b[j, 2] > 0)
    return np.c_[a[k], b[j[k], 2:]]


def fields():
    from obtain import roster

    uris = {**roster(), **roster(True)}
    out = {}
    for ch in "ubiv":
        k = ("14" if ch == "v" else "19") + ch
        k2 = "26" + ch
        a, b = [surroundings(uris[v], v) for v in (k, k2)]
        out[ch] = match(a, b)
        print(k, len(a), len(b), len(out[ch]), flush=True)
    return out


def acceptance(stamp, n=96):
    # One µJy total extra light. Pair on forecast positions. Evaluate only
    # the increment, since the host and local aperture operations are linear.
    a, p, mat, ps = stamp
    pix = np.sqrt(-np.linalg.det(mat))
    q = 5
    m = 2 * q * int(np.ceil(1.0 / pix)) + q
    y, x = np.indices((m, m), dtype=float)
    X, Y = (
        coords(PA).T @ mat @ np.array([x - m // 2, y - m // 2]).reshape(2, -1) / q
    ).reshape(2, m, m)
    random = np.random.default_rng(22126)
    ans = []
    for j in range(n):
        values = np.zeros_like(X)
        frac = random.uniform(1 / 3, 2 / 3)
        for x0, f in [
            (random.normal(0.416, 0.01), frac),
            (random.normal(0.493, 0.01), 1 - frac),
        ]:
            mask = np.hypot(X - x0, Y - random.normal(0, 0.015)) <= random.uniform(
                0.040, 0.070
            )
            values[mask] += f / mask.sum()
        sig = random.uniform(0.03, 0.045)
        halo = random.uniform(0.10, 0.25)
        img = (1 - halo) * gaussian_filter(
            values, q * sig / pix
        ) + halo * gaussian_filter(values, q * 0.102 / pix)
        block = img.reshape(m // q, q, m // q, q).sum(axis=(1, 3))
        ans.append(net([(block, np.array([len(block) // 2] * 2), mat, ps)])[1])
    return np.array(ans)
