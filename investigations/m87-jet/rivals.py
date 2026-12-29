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


def alternatives(templates, dates, target, year):
    """An equally flexible fixed-site rival using only pre-Webb templates."""
    mask = select("DW")
    ij = np.array(np.where(mask), float)
    curves = [spline_filter(im) for im in templates]

    def shift(model, mas):
        return map_coordinates(
            model, ij - np.array([[0], [mas * 0.001 / SCALE]]), order=3, prefilter=False
        )

    values = target[mask]
    scores = []
    for speed in (0, 5.7, 8.5):
        shifted = [
            shift(t, (year - d) * speed) for t, d in zip(curves, dates, strict=True)
        ]
        scores.append(residual(values, shifted))
    # Dormant site. Choose its shape and location once, independently of which
    # Webb data are scored. Its intensity can vary across the epochs.
    for epoch in [2025, 2026, 2027]:
        ahead = shift(curves[-1], (epoch - dates[-1]) * 8.5)
        scores.append(residual(values, [templates[1][mask], templates[2][mask], ahead]))
    return np.array(scores)


def native_peak(archive, rows, i, subtract=True, width=0.065):
    from align import PATCH, X, Y
    from profiles import blur, peak

    data = np.zeros_like(X)
    data[PATCH] = archive[f"native{i}"]
    if subtract:
        # Fit a local plane outside D West. No common reference resampling
        # or transverse galaxy model from the original measurement.
        side = PATCH & (abs(Y) > 0.42)
        design = np.stack([np.ones_like(X), X - 4, Y], axis=-1)
        coef = np.linalg.lstsq(design[side], data[side], rcond=None)[0]
        data[PATCH] -= design[PATCH] @ coef
    out = peak(blur(data, rows[i]["camera"], width), "DW")
    assert np.isfinite(out).all()
    return out


def direct(archive, rows, excluded=0):
    from align import DIRECT, match, stats

    def catalog(k):
        c = archive[f"c{k}"]
        return c[abs(c[:, 1]) > excluded]

    first = DIRECT[0]
    answer = []
    for target in DIRECT[1:]:
        v, hold, res, n, _ = match(catalog(first), catalog(target))
        row = []
        for subtract, width in [(True, 0.065), (False, 0.065), (True, 0.080)]:
            a, b = [
                native_peak(archive, rows, j, subtract, width) for j in (first, target)
            ]
            diff = np.linalg.solve((np.eye(2) + v[1:]).T, b - v[0]) - a
            row.append(1000 * diff[0])
        print(
            "Direct",
            first,
            target,
            "exclude",
            excluded,
            "fit/check",
            n,
            len(hold),
            "residuals",
            stats(res),
            "peak shifts",
            np.round(row, 3),
        )
        answer.append(row)
    return np.array(answer)
