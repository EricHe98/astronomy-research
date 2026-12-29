"""Hold the inferred stellar surface fixed between observing programs."""

import numpy as np

from assess import calibrate, coords, fit
from native import Fit


def predict(previous, rows, data):
    b, _, t, _ = fit(previous, coords(previous.count))
    coef = previous.fac.solve(previous.T @ (previous.z - t @ b))
    a, e, q, cd, xy = [data[k] for k in ("rate", "err", "dq", "cd", "xy")]
    years = np.ones(len(a), int)
    m = Fit(
        a,
        e,
        q,
        cd,
        xy,
        years,
        modes=8,
        t=np.array([r["t"] for r in rows]),
        fixed=(previous.normal, coef),
    )
    m.epoch[:] = 0
    m.which[:] = 0
    m.count = 1
    m.groups = rows
    m.psf = previous.psf
    return m


def measure(m):
    orig = coords(3)[-1:]
    xy = np.array([coords(3, r)[-1:] for r in np.arange(0, 360, 10)])
    # Alternate reductions can subtract a real point to different degrees.
    # Project a separate analytic profile through the actual masks and fit.
    from trial import source

    scores, response = [], []
    for p in xy:
        flux, cov, _, projected = fit(m, p)
        scores.append(flux)
        kernel = (m.w[:, None] * projected) @ cov
        dx, dy = np.moveaxis(m.inv[m.L] @ p[0].T, 1, 0)
        rr = (dx - m.x[:, None]) ** 2 + (dy - m.y[:, None]) ** 2
        response.append(
            [(source(rr, width) * kernel).sum(axis=0) for width in [0.9, 1.0, 1.1]]
        )
    sep = np.linalg.norm(xy[:, :, :, None, :] - orig[:, None, :, :], axis=-1).min(
        axis=-1
    )[:, 0, :]
    return np.concatenate(
        [np.stack([scores, sep], axis=-1), np.swapaxes(response, 1, 2)], axis=-1
    )


def disjoint(rows, data):
    """Two disjoint subsets, each including a change of roll. No earlier reference images."""
    parts = []
    for extreme in [True, False]:
        keep = np.array([(round(r["angle"]) in (118, 143)) == extreme for r in rows])
        m = calibrate(
            [row for flag, row in zip(keep, rows, strict=True) if flag],
            {k: v[keep] for k, v in data.items()},
        )
        parts.append(measure(m))
    return np.array(parts)
