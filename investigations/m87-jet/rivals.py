"""D West diagnostic. Compare two endpoint templates under translation and fixed reweighting."""

import numpy as np
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import nnls

from profiles import SCALE, select


def residual(t, profiles):
    # Independent amplitudes and one common additive background.
    a = np.column_stack(profiles)
    a = a - a.mean(axis=0)
    v = t - t.mean()
    return (nnls(a, v)[1] / np.linalg.norm(v)) ** 2


def duel(im, ids, dates):
    """Compare images between the endpoints, never fit to the endpoints themselves."""
    a, b = ids
    mask = select("DW")
    ij = np.array(np.where(mask), float)
    model = [spline_filter(im[k]) for k in ids]

    def fixed(k):
        return im[k][mask]

    def shifted(k, dt):
        return map_coordinates(
            k, ij - np.array([[0], [dt * 0.0085 / SCALE]]), order=3, prefilter=False
        )

    results = {}
    for j in im:
        if dates[a] < dates[j] < dates[b]:
            dt = (dates[j] - dates[ids]) / 365.25
            t = fixed(j)
            results[j] = [
                residual(t, [fixed(a), fixed(b)]),
                residual(t, [shifted(x, d) for x, d in zip(model, dt, strict=True)]),
            ]
    return results
