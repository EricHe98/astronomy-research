"""Retrospective morphology checks. Do not interpret angular ranks as Gaussian tails."""

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

from assess import coords, design


def alternatives(m):
    # Keep b and the earlier planets at the same coordinates in every fit.
    pos = coords(3)[-m.count :]
    t = design(m, pos)[:, :-1]
    f = m.residual(t)
    w = m.w
    inv = np.linalg.inv(t.T @ (w[:, None] * f))
    clean = m.res - f @ inv @ (t.T @ m.yw)
    selected = m.epoch == m.count - 1
    idx = m.L[selected]
    x, y = m.x[selected], m.y[selected]
    rot = m.inv[idx]
    m0 = m.inv[m.which == m.count - 1].mean(axis=0)
    grid = np.array(
        [
            (i, j)
            for i in [0, -20, 20, -40, 40]
            for j in [0, -20, 20, -40, 40]
            if i * i + j * j <= 40**2
        ]
    )
    result = []
    for ang in range(0, 360, 10):
        loc = coords(3, ang)[2, 1]
        # Same positions and widths for a sky source and a feature at a constant
        # displacement from the stellar core in detector coordinates. The latter
        # can scale with the primary or have constant flux.
        row = []
        for rec in [m.psf, gaussian_filter(m.psf, 2.0)]:
            for frame in ["sky", "fixed", "proportional"]:
                response = []
                for shift in grid:
                    if frame == "sky":
                        u, v = np.moveaxis(rot @ (loc + shift), 1, 0)
                    else:
                        u, v = m0 @ (loc + shift)
                    z = map_coordinates(
                        rec,
                        [(y - v) * 2 + 20, (x - u) * 2 + 20],
                        order=3,
                        prefilter=False,
                    )
                    if frame == "proportional":
                        z *= m.scale[idx]
                    response.append(z)
                a = np.array(response).T
                # Only the February rows are nonzero. Project through the
                # regularized stellar inverse before computing the gain.
                wt = w[selected, None] * a
                s = m.A[selected].T @ wt
                d = f[selected].T @ wt
                norm = (
                    (a * wt).sum(0)
                    - (s * m.fac.solve(s)).sum(0)
                    - (d * (inv @ d)).sum(0)
                )
                assert norm.min() > 0
                num = clean[selected] @ wt
                row.append(np.c_[grid, num / norm, np.maximum(num, 0) ** 2 / norm])
        result.append(row)
    return np.array(result)


def shape(m, epoch, planet, level):
    """At a fixed location compare a point with a patch, then repeat on artificial planets."""
    from trial import source

    # Remove other fixed planet columns and their fitted signal.
    allpos = coords(3)[: m.count] if m.count > 1 else coords(3)[-1:]
    t = np.delete(design(m, allpos), 2 * epoch + planet, axis=1)
    f = m.residual(t)
    w = m.w
    inv = np.linalg.inv(t.T @ (w[:, None] * f))
    clean = m.res - f @ inv @ (t.T @ m.yw)
    sel = m.epoch == epoch
    ii = m.L[sel]
    keys = m.inv[ii]
    results = []
    anglegrid = range(0, 360, 10)
    for ang in anglegrid:
        loc = coords(3, ang)[epoch if m.count > 1 else -1, planet]
        a = np.array(
            [
                m.template(loc, emp=psf) * sel
                for psf in [m.psf, gaussian_filter(m.psf, 2.0)]
            ]
        ).T
        b = m.residual(a) - f @ inv @ (f.T @ (w[:, None] * a))
        gram = a.T @ (w[:, None] * b)
        num = a.T @ (w * clean)
        gain = np.maximum(num, 0) ** 2 / np.diag(gram)
        joint = np.linalg.solve(gram, num)
        amp = num / np.diag(gram)
        # Matched brightness, other widths and a small offset from the nominal location.
        trials = []
        for scale, delta in [
            (1, [0, 0]),
            (0.9, [8, 0]),
            (1.1, [-8, 0]),
            (1, [0, 8]),
            (1, [0, -8]),
        ]:
            u, v = np.moveaxis(keys @ (loc + delta), 1, 0)
            model = source((u - m.x[sel]) ** 2 + (v - m.y[sel]) ** 2, scale)
            d = b[sel].T @ (w[sel] * model) * level
            z = np.maximum(num + d, 0) ** 2 / np.diag(gram)
            trials.append(z[1] - z[0])
        distance = np.min(np.linalg.norm(loc - allpos[epoch], axis=1))
        results.append([distance, *amp, *gain, *joint, *trials])
    return np.array(results)


def track(m, levels):
    """Profile the same star + b against moving and stationary sky knots.

    Both hypotheses end at c in February. Give each the same three nonnegative
    rates, and rerun both on rotated residuals with either signal injected.
    """
    from scipy.optimize import nnls

    from trial import source

    assert m.count == 3
    real = coords(3)
    b = design(m, real)[:, ::2]
    fb = m.residual(b)
    inv = np.linalg.inv(b.T @ (m.w[:, None] * fb))
    clean = m.res - fb @ inv @ (b.T @ m.yw)

    def compare(angle, shift, psf, inject):
        moving = coords(3, angle)[:, 1] + shift
        fixed = np.repeat(moving[-1:], 3, axis=0)
        dist = min(
            np.linalg.norm(pos[:, None] - real, axis=-1).min()
            for pos in (moving, fixed)
        )
        # Shared last column. Projection of an injected signal is exact for
        # these fixed stellar weights, masks, core and centroids.
        t = np.column_stack(
            [
                m.template(pos[i], emp=psf) * (m.epoch == i)
                for pos, n in ((moving, 3), (fixed, 2))
                for i in range(n)
            ]
        )
        f = m.residual(t) - fb @ inv @ (fb.T @ (m.w[:, None] * t))
        gram = t.T @ (m.w[:, None] * f)
        rhs = t.T @ (m.w * clean)
        vec = [rhs]
        for pos in (moving, fixed) if inject else ():
            u, v = np.moveaxis(np.einsum("ijk,ik->ij", m.inv, pos[m.which])[m.L], 1, 0)
            implant = source((u - m.x) ** 2 + (v - m.y) ** 2) * levels[m.epoch]
            vec.append(rhs + f.T @ (m.w * implant))
        row = [angle, dist]
        for num in vec:
            for ii in ([0, 1, 2], [3, 4, 2]):
                L = np.linalg.cholesky(gram[np.ix_(ii, ii)])
                rates, _ = nnls(L.T, np.linalg.solve(L, num[ii]))
                row.extend([rates @ num[ii], *rates])
        if not inject:
            # Stress the contribution of 2020 by setting c dark for both fits.
            for ii in ([1, 2], [4, 2]):
                L = np.linalg.cholesky(gram[np.ix_(ii, ii)])
                rates, _ = nnls(L.T, np.linalg.solve(L, rhs[ii]))
                row.append(rates @ rhs[ii])
        return row

    fixed = [compare(a, 0, m.psf, True) for a in range(0, 360, 10)]
    grid = []
    for width, psf in [(0, m.psf), (1, gaussian_filter(m.psf, 2.0))]:
        for x in [0, -20, 20, -40, 40]:
            for y in [0, -20, 20, -40, 40]:
                if x * x + y * y <= 40**2:
                    grid.append([width, x, y, *compare(0, [x, y], psf, False)[2:]])
    return np.array(fixed), np.array(grid)
