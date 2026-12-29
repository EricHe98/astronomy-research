"""Registration and extraction on a fixed tangent grid. East and north in arcsec."""

import numpy as np
from scipy import ndimage as nd
from scipy.spatial import cKDTree

from obtain import get

SKY = np.array([55.990, 32.012])
DEG = np.array([3600 * np.cos(np.deg2rad(SKY[1])), 3600])
# Caratti o Garatti et al. 2024 Table 1 in published order
LABEL = ["2R", "1R", "1", "2", "3", "4", "5", "BS4", "BS3", "BS2", "BS1"]
POS = np.array(
    [
        [55.9855237, 32.0144652],
        [55.9861638, 32.0141036],
        [55.9883338, 32.0132814],
        [55.9888571, 32.0130183],
        [55.9899822, 32.0124774],
        [55.9905371, 32.0122722],
        [55.9962485, 32.0104424],
        [55.9944886, 32.0105781],
        [55.9975519, 32.0097905],
        [55.9985417, 32.0095831],
        [55.9995251, 32.0095191],
    ]
)
XY = (POS - SKY) * DEG
AXIS = np.array([np.sin(np.deg2rad(116.1)), np.cos(np.deg2rad(116.1))])
CROSS = AXIS[::-1] * [-1, 1]
DX = {"212": 0.032, "470": 0.062, "466": 0.062}


def cut(im, w, center, xy, dx):
    # Exact WCS at center, linearize in each stamp. Check at all 4 corners.
    u = w.all_world2pix(
        [
            SKY + center / DEG,
            SKY + (center + [1, 0]) / DEG,
            SKY + (center + [0, 1]) / DEG,
        ],
        0,
    )
    B = u[1:] - u[0]
    q = xy * dx
    test = np.array([[q[0], q[-1]], [q[-1], q[0]], [q[0], q[0]], [q[-1], q[-1]]])
    assert (
        abs(w.all_world2pix(SKY + (center + test) / DEG, 0) - (u[0] + test @ B)).max()
        < 0.005
    )
    loc = u[0] + np.stack(np.meshgrid(q, q), -1) @ B
    x, y = loc.reshape(-1, 2).min(0).astype(int) - 8
    X, Y = loc.reshape(-1, 2).max(0).astype(int) + 9
    z = im[y:Y, x:X].astype("f")
    use = np.isfinite(z)
    co = (loc - [x, y]).transpose(2, 0, 1)[::-1]
    val = nd.map_coordinates(np.where(use, z, 0), co, order=3)
    ok = (
        nd.map_coordinates(nd.minimum_filter(use.astype(float), 5), co, order=1) > 0.999
    )
    return np.where(ok, val, np.nan)


def stars(im, w, band):
    dx = DX[band]
    x, y = w.all_world2pix([SKY], 0)[0].astype(int)
    half = int(73 / dx)
    x = max(0, x - half)
    y = max(0, y - half)
    z = im[y : y + 2 * half, x : x + 2 * half].astype("f")
    valid = np.isfinite(z)
    z[~valid] = np.nanmedian(z)
    h = nd.gaussian_filter(z, 1.0) - nd.gaussian_filter(z, 4.0)
    med = np.median(h)
    sig = 1.4826 * np.median(abs(h - med))
    peaks = np.argwhere(
        (h > med + 12 * sig)
        & (h == nd.maximum_filter(h, 11))
        & nd.minimum_filter(valid, 15)
    )
    idx = np.argsort(h[tuple(peaks.T)])[::-1][:4000]
    table = []
    rr, cc = np.mgrid[-6:7, -6:7]
    for r, c in peaks[idx]:
        if min(r, c) < 7 or r + 7 >= len(h) or c + 7 >= h.shape[1]:
            continue
        box = z[r - 6 : r + 7, c - 6 : c + 7]
        a = np.maximum(box - np.median(box), 0)
        if not a.max() > 0:
            continue
        yy, xx = nd.center_of_mass(a)
        if np.hypot(yy - 6, xx - 6) > 1.45:
            continue
        v = np.stack([cc + 6 - xx, rr + 6 - yy], -1).reshape(-1, 2)
        l, m = np.linalg.eigvalsh((v.T * a.ravel()) @ v / a.sum())
        if not (0.32 < l < 5 and m / l < 2.25 and a.max() / a.sum() > 0.037):
            continue
        table.append([x + c + xx - 6, y + r + yy - 6, a.sum(), l, m])
    print("stars", len(peaks), len(table), sig, flush=True)
    t = np.array(table)
    t[:, :2] = (w.all_pix2world(t[:, :2], 0) - SKY) * DEG
    outside = (abs((t[:, :2] - XY[2]) @ CROSS) > 10) | (
        np.linalg.norm(t[:, :2], axis=1) > 60
    )
    return t[outside]


def match(a, b):
    z = cKDTree(b[:, :2])
    pairs = []
    for i, p in enumerate(a[:, :2]):
        for j in z.query_ball_point(p, 1.5):
            if 0.2 < b[j, 2] / a[i, 2] < 5:
                pairs.append((i, j))
    pairs = np.array(pairs)
    v = b[pairs[:, 1], :2] - a[pairs[:, 0], :2]
    cnt = cKDTree(v).query_ball_point(v, 0.065, return_length=True)
    shift = v[np.argmax(cnt)]
    use = np.linalg.norm(v - shift, axis=1) < 0.13
    cand = pairs[use]
    return np.c_[a[cand[:, 0]], b[cand[:, 1]]]


def grab(band):
    images = [get(band, j) for j in range(2)]
    sources = [stars(im, w, band) for im, w, *_ in images]
    ties = match(*sources)
    v = ties[:, 5:7] - ties[:, :2]
    med = np.median(v, axis=0)
    print("reference field", len(ties), med, 1.4826 * np.median(abs(v - med), axis=0))
    return images, ties


def export(band):
    from obtain import C

    images, ties = grab(band)
    shift = np.median(ties[:, 5:7] - ties[:, :2], axis=0)
    stamps = []
    for p in XY:
        n = int(np.ceil(2.5 / DX[band]))
        stamps.append(
            [
                cut(im, w, p + shift * j, np.arange(-n, n + 1), DX[band])
                for j, (im, w, *_) in enumerate(images)
            ]
        )
    np.savez_compressed(
        C / f"{band}.npz",
        band=band,
        images=np.stack(stamps),
        ties=ties,
        mjd=[v[2] for v in images],
        hashes=[v[3] for v in images],
    )


if __name__ == "__main__":
    import sys

    export(sys.argv[1])
