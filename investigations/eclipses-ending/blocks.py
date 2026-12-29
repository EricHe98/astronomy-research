"""Independent error blocks for the eclipse comparison and detector-space checks."""

import numpy as np
from profiles import pulse

GROUPS = ((14, 15), (41,), (54, 55), (74,), (81, 82))


def budget(fits, inj):
    med = {}
    qerr = {}
    for sec in sum(GROUPS, ()):
        obs = np.array([v for s, c, w, v, stat in fits if s == sec])
        v = obs[:, 0, :]
        n = len(obs)
        assert np.isfinite(v).all()
        med[sec] = np.median(obs[:, :, 1:3], axis=0)
        test = inj[
            (inj[:, 0] == sec)
            & (inj[:, 2] == (72 if sec <= 15 else 50 if sec <= 55 else 23))
        ]
        dist = test[:, 6:8] - test[:, [4, 2]]
        lo, bias, hi = np.percentile(dist, [16, 50, 84], axis=0)
        scatter = np.maximum.reduce(
            [
                np.std(v[:, 1:3], axis=0, ddof=1),
                np.median(v[:, 4:6], axis=0),
                (hi - lo) / 2,
            ]
        )
        qerr[sec] = np.hypot(1.2533 * scatter / np.sqrt(n), bias)
    grid = []
    err = []
    for group in GROUPS:
        x = np.array([med[s] for s in group])
        grid.append(np.mean(x, axis=0))
        noise = np.sqrt(np.sum(np.square([qerr[s] for s in group]), axis=0)) / len(
            group
        )
        err.append(np.hypot(noise, np.ptp(x[:, 0, :], axis=0) / 2))
    grid = np.array(grid)
    err = np.array(err)
    alt = np.mean(grid[:2], axis=0) - np.mean(grid[-2:], axis=0)
    common = np.max(np.abs(alt - alt[0]), axis=0)
    scale = np.sqrt(np.sum(err[[0, 1, 3, 4]] ** 2, axis=0) / 4 + common**2)
    return grid, err, alt, common, scale


def difference(x, clean, dt, xy, center, width):
    # Difference counts in each pixel. Both a trend and an intercept per pixel.
    t = pulse(x - center, dt, width, 1.65)
    m = np.c_[np.ones(len(x)), x, -t]
    d = np.linalg.lstsq(m, clean.reshape(len(x), -1), rcond=None)[0][-1].reshape(11, 11)
    yy, xx = np.indices(d.shape)
    return d, np.stack((xx - xy[0], yy - xy[1]))


def locate(d, p):
    radii = np.hypot(*p)
    # Signed centroid in the local region, background from the outer pixels.
    z = (d - np.median(d[radii > 3])) * (radii < 2.5)
    return (p * z).sum(axis=(1, 2)) / z.sum(), z.sum()
