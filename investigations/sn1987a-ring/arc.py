"""Southwest validation. Pixel-center membership, offsets in milliarcseconds."""

import numpy as np

from ring import M, agg, band, change, fftconvolve, load


def coordinates(xy=(0, 0), mat=M):
    y, x = np.mgrid[-76:77, -76:77] * 20
    u, v = (
        np.linalg.inv(mat) @ (np.array([x, y]).reshape(2, -1) - np.array(xy)[:, None])
    ).reshape(2, 153, 153)
    return np.hypot(u, v), np.arctan2(v, u) % (2 * np.pi) * 12 / np.pi


def flux(
    a, b, xy=(0, 0), lo=680, hi=1080, start=1, width=3, psf=True, background=1540, mat=M
):
    r, t = coordinates(xy, mat)
    s = a["scene"]
    sky = np.median(s[r > background]) if background else 0
    z = s - sky
    if psf:
        z = fftconvolve(z, b["psf"], "same")
    return np.bincount(
        np.floor((t - start) % 24 / width).astype(int).ravel(),
        (z * ((r >= lo) & (r < hi))).ravel(),
        minlength=24 // width,
    )


def ratio(a, b, **opts):
    return flux(b, a, **opts) / flux(a, b, **opts)


def epochs(data, k):
    v = band(data, k)
    return (
        [v[0], *v[1:]]
        if k < 500
        else [
            min(v, key=lambda r: abs(r["time"] - 59828)),
            *[r for r in v if r["time"] > 60000],
        ]
    )


def aperture(m, xy, shape, offset, lo=0.68, hi=1.08, step=16, start=1):
    """Fractional area at native sampling, offsets and radii in arcseconds."""
    y, x = np.indices(shape)
    ti = (np.arange(step) + 0.5) / step - 0.5
    base = np.linalg.solve(M, m)
    a = (
        base @ np.stack((x - xy[0], y - xy[1])).reshape(2, -1)
        - np.linalg.solve(M, offset)[:, None]
    )
    u, v = (
        a[:, :, None]
        + (base @ np.array(np.meshgrid(ti, ti)).reshape(2, -1))[:, None, :]
    )
    dist = np.hypot(u, v)
    group = np.floor((np.arctan2(v, u) * 12 / np.pi - start) % 24 / 3)
    return np.array(
        [np.mean((dist >= lo) & (dist < hi) & (group == i), axis=1) for i in range(8)]
    )


def report(data):
    for k in [150, 356, 200, 444, 625, 657]:
        a, *late = epochs(data, k)
        for b in late:
            q = ratio(a, b)
            print(
                k,
                int(b["time"]),
                f"SW {q[6]:.3f}",
                "all",
                q.round(3),
                "r",
                round(agg(change(a, b)), 1),
            )


if __name__ == "__main__":
    report(load())
