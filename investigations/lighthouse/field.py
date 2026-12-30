"""Relative aspect test, independent of the central filament."""

import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree
from reduce import xy, tangent, fits, product, project


def field_points(group):
    out = []
    for rec in group:
        o = int(rec["meta"][0])
        with fits.open(product(o, "evt2")) as f:
            a = f["EVENTS"]
            d = a.data
            sel = (d["ccd_id"] < 4) & (d["energy"] >= 1000) & (d["energy"] < 7000)
            out.append(project(xy(a, *tangent(o), sel) - rec["meta"][4:6]))
    return np.concatenate(out)


def references(old, late):
    p = field_points(old)
    q = field_points(late)
    edges = np.arange(-350.5, 351)
    image = np.histogram2d(*p.T, bins=(edges, edges))[0]
    z = gaussian_filter(image, 1.3)
    xy = np.column_stack(np.where((z == maximum_filter(z, 13)) & (z > 0.50))) - 350
    r = np.linalg.norm(xy, axis=1)
    # Use outer point-like peaks only. Avoid the jet on either side and the trail.
    x, y = xy.T
    good = (r > 140) & (r < 320) & (abs(y) > 95) & (x < 140)
    xy = xy[good]
    tree = cKDTree(p)

    def counts(rad):
        return tree.query_ball_point(xy, rad, return_length=True)

    bright = (counts(3) > 15) & (counts(3) > 0.55 * counts(7))
    xy = xy[bright]
    oldpos = np.array([p[sel].mean(axis=0) for sel in tree.query_ball_point(xy, 3.0)])
    # Globally compare orientations over ±12 degrees, including the tilt
    # needed for the linear-frame loophole. No late detections are selected.
    angle = np.arange(-240, 241) * 0.05
    basis = np.exp(1j * np.deg2rad(angle))
    w = (oldpos[:, 0] + oldpos[:, 1] * 1j)[:, None] * basis
    grid = np.stack((w.real, w.imag), axis=-1)
    latecount = cKDTree(q).query_ball_point(grid, 3.0, return_length=True)
    return oldpos, angle, latecount


if __name__ == "__main__":
    from obtain import SETS

    for o in SETS["edge"]:
        with fits.open(product(o, "evt2")) as f:
            a = f["EVENTS"]
            pos = project(xy(a, *tangent(o), a.data["ccd_id"] < 4))
            x = pos[abs(pos[:, 1]) < 90, 0]
            print(o, "furthest event down strip", x.max())
            assert x.max() < 90
