"""Localize frequency pairs without input positions, with the same sky search for the null."""

import numpy as np
from scipy.optimize import minimize
from spatial import RA, DEC, ARC, NEAR, grid, project_maps, compute, GROUPS
from astropy.coordinates import SkyCoord


def anchors():
    b = SkyCoord(
        ["05:26:21.14 -68:46:44.5", "05:26:36.95 -68:48:01.1"],
        unit=("hourangle", "deg"),
    )
    return np.array(
        [(b.ra.deg - RA) * 3600 * np.cos(np.deg2rad(DEC)), (b.dec.deg - DEC) * 3600]
    ).T


def stack(obs, points, ix, width=0.8):
    # Weight by valid observing duration, fitting independent phases each season.
    seasons = sorted({int(o["season"]) for o in obs})
    fields = []
    for s in seasons:
        part = [o for o in obs if int(o["season"]) == s]
        fields.append(
            project_maps(part, points, ix, width=width)
            * np.sqrt(sum(o["weight"] for o in part))
        )
    return np.array(fields)


def peaks(obs, bands=(0, 1), width=0.8, step=0.4):
    pts = grid(5.8, step)

    def scores(p):
        return np.sum(stack(obs, p, list(bands), width) ** 2, axis=(0, 1, 2))

    z = scores(pts)
    seeds = []
    out = []
    for i in np.argsort(-z):
        seed = pts[i].clip(-5.8, 5.8)
        if any(np.linalg.norm(seed - a) < 1.5 for a in seeds):
            continue
        seeds.append(seed)
        r = minimize(
            lambda x: -scores(x[None])[0],
            seed,
            bounds=[(-5.8, 5.8)] * 2,
            method="Nelder-Mead",
            options=dict(
                xatol=1e-4,
                fatol=1e-10,
                initial_simplex=seed + np.array([[0.0, 0.0], [0.05, 0.0], [0.0, 0.05]]),
            ),
        )
        assert r.success
        out.append([*r.x * ARC, np.sqrt(-r.fun)])
        if len(out) == 2:
            break
    return np.array(out)


def full(obs, step=0.4, separate=False):
    g = grid(5.8, step)
    ix = np.arange(2 * len(NEAR) + 2)
    A = stack(obs, g, ix)
    D = (A**2).sum((0, 2))
    z = np.vstack([D[:2].sum(0), D[2:].reshape(2, len(NEAR), len(g)).sum(0)])
    if separate:
        # Preserve joint and per-frequency look-elsewhere comparisons.
        single = np.concatenate(
            [D[:2, None], D[2:].reshape(2, len(NEAR), len(g))], axis=1
        )
        return np.sqrt(single.max(axis=2)), np.sqrt(z.max(axis=1))
    return z, g


if __name__ == "__main__":
    print("anchors", anchors(), flush=True)
    early = compute(GROUPS[0] + GROUPS[1], "fast")
    for seasons in [[0], [1], [0, 1]]:
        obs = [o for o in early if int(o["season"]) in seasons]
        for bands in [[0], [1], [0, 1]]:
            print(seasons, bands, peaks(obs, bands).round(3), flush=True)
    z, g = full(early)
    maxima = z.max(1) ** 0.5
    print(
        "target",
        maxima[0],
        "exceed",
        sum(maxima[1:] >= maxima[0]),
        "null",
        np.percentile(maxima[1:], [5, 50, 95, 100]),
    )
