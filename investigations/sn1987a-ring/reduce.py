"""Local translation from field stars, samples on a common west/north grid."""

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

from obtain import read, select

S = 0.02
# W,N arcsec relative to nominal WCS, from the optical calibration fields.
STARS = np.array(
    [
        [1.98, -1.0],
        [-3.65, 1.86],
        [0.95, -2.86],
        [1.34, 2.53],
        [-2.38, 3.52],
        [-3.45, -3.08],
        [4.20, -3.85],
        [4.87, -4.68],
        [2.02, 2.17],
        [-1.39, -0.80],
    ]
)


# Last two exceptionally bright/saturated in some visits. Registration cross-check only.
def localize(frame, m, x0, positions):
    out = []
    sc = np.sqrt(abs(np.linalg.det(m)))
    for ref in positions:
        xy = x0 + np.linalg.solve(m, ref)
        x, y = np.round(xy).astype(int)
        r = int(np.ceil(0.32 / sc))
        h = frame[y - r : y + r + 1, x - r : x + r + 1]
        if h.shape != (2 * r + 1,) * 2 or not np.isfinite(h).all():
            out.append((np.nan, np.nan))
            continue
        yy, xx = np.mgrid[-r : r + 1, -r : r + 1]
        g = gaussian_filter(h, 0.85)
        i, j = np.unravel_index(np.argmax(g), g.shape)
        dx, dy = xx[i, j], yy[i, j]
        for _ in range(16):
            rr = ((xx - dx) ** 2 + (yy - dy) ** 2) * sc**2
            u = (h - np.median(h)) * np.exp(-0.5 * rr / max(0.066, sc * 1.65) ** 2)
            if u.sum() <= 0:
                break
            dx, dy = (u * xx).sum() / u.sum(), (u * yy).sum() / u.sum()
        pt = m @ ([x + dx, y + dy] - x0)
        out.append(pt if np.linalg.norm(pt - ref) < 0.26 else (np.nan, np.nan))
    return np.array(out)


def sample(im, m, xy, c, r):
    y, x = np.mgrid[-r : r + 1, -r : r + 1]
    xy = xy[:, None] + np.linalg.solve(
        m, c[:, None] + np.array([x.ravel(), y.ravel()]) * S
    )
    return map_coordinates(np.nan_to_num(im), xy[::-1], order=3, cval=np.nan).reshape(
        x.shape
    )


def scene(row, ref=None):
    name = row["name"]
    w, frame, x0, _ = read(name)
    m = w.pixel_scale_matrix * 3600
    m[0] *= -1
    # restrict memory and spline prefilter to the neighborhood
    x = int(x0[0])
    left = max(x - int(7 / np.linalg.norm(m[:, 0])), 0)
    im = np.array(frame[:, left : 2 * x - left], float)
    x0[0] -= left
    cent = localize(im, m, x0, STARS)
    if ref is None:
        return cent
    dif = cent - ref
    delta = np.nanmedian(dif[:8], axis=0)
    good = np.linalg.norm(dif - delta, axis=1) < 0.045
    good[8:] = False
    assert good.sum() >= 3, (name, dif)
    delta = np.median(dif[good], axis=0)
    # Use all isolated anchors after subtracting their local sky.
    stamps = []
    for c in cent[good]:
        z = sample(im, m, x0, c, 15)
        if not np.isfinite(z).all():
            continue
        r = np.hypot(*np.mgrid[-15:16, -15:16])
        z -= np.median(z[r >= 12])
        if z[r < 11].sum() > 0:
            stamps.append(z / z[r < 11].sum())
    assert len(stamps) >= 3
    p = np.median(stamps, axis=0)
    p *= np.clip((15 - r) / 4, 0, 1)
    p /= p.sum()
    center = np.array([0.070, -0.015]) + delta
    data = sample(im, m, x0, center, 76)
    assert np.isfinite(data).all()
    print(
        name[:15],
        good.sum(),
        (delta * 1000).round(1),
        np.std(1000 * dif[good], axis=0).round(1),
        round(p.max(), 4),
        flush=True,
    )
    return {
        "scene": data.astype("f4"),
        "psf": p.astype("f4"),
        "centroid": cent,
        "offset": delta,
        "good": good,
    }


def pack(stage):
    ref = scene(select("cal")[-1])
    a = select(stage)
    products = [scene(row, ref) for row in a]
    np.savez_compressed(
        "images.npz",
        **{k: np.stack([v[k] for v in products]) for k in products[0]},
        name=[r["name"] for r in a],
    )


if __name__ == "__main__":
    import sys

    pack(sys.argv[1])
