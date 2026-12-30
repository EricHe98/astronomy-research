"""Project event lists and estimate fractional on-chip area from dither."""

import numpy as np
from control import xy, anchor, tangent
from obtain import product, SETS, CACHE
from astropy.io import fits

ANGLE = 301.0
u = np.arange(0, 331)
v = np.arange(-90, 91)
centers = np.arange(105, 300, 30)


def project(xy, pa=ANGLE):
    a = np.radians(pa)
    return xy @ np.array([[np.sin(a), np.cos(a)], [np.cos(a), -np.sin(a)]])


def available(pos, pixels, chip, points):
    # The global scatter in chip position at a given sky location is dominated
    # by spacecraft dithering. Integrate its empirical marginal distributions.
    coverage = 0.0
    for i in np.unique(chip):
        if i > 3:
            continue
        mask = chip == i
        X = np.column_stack([pos[mask], np.ones(mask.sum())])
        T = np.linalg.lstsq(X, pixels[mask], rcond=None)[0]
        residual = pixels[mask] - X @ T
        on = 1.0
        for j in (0, 1):
            s = np.sort(residual[:, j])
            pred = points @ T[:2, j] + T[2, j]
            on = (
                on
                * (np.searchsorted(s, 1022.5 - pred) - np.searchsorted(s, 1.5 - pred))
                / len(s)
            )
        coverage = coverage + on
    return np.minimum(coverage, 1.0)


def reduce(obs):
    path = CACHE / str(obs) / "strip.npz"
    if not path.exists():
        with fits.open(product(obs, "evt2")) as f:
            a = f["EVENTS"]
            h = a.header
            d = a.data
            # Use the ACIS imaging array only.
            sel = d["ccd_id"] < 4
            pt = xy(a, *tangent(obs), sel)
            ccd = d["ccd_id"][sel]
            energy = d["energy"][sel]
            keep = (energy >= 1000) & (energy < 7000)
            c, n, err = anchor(pt[keep])
            cur = project(pt - c)
            pix = np.stack([d[k][sel] for k in ("chipx", "chipy")], axis=1)
            grid = np.stack(
                np.meshgrid(u[:-1] + 0.5, v[:-1] + 0.5, indexing="ij"), axis=-1
            )
            exp = available(cur, pix, ccd, grid)
            choose = keep & (cur[:, 0] >= 0) & (cur[:, 0] < 330) & (abs(cur[:, 1]) < 90)
            phot = np.column_stack([cur[choose], energy[choose]]).astype("f4")
            meta = np.r_[
                obs,
                (h["TSTART"] + h["TSTOP"]) / 172800 + h["MJDREF"],
                h["EXPOSURE"],
                h["ROLL_NOM"],
                c,
                n,
                err,
            ]
            np.savez_compressed(path, expo=exp.astype("f4"), phot=phot, meta=meta)
    with np.load(path) as f:
        return {k: f[k] for k in f.files}


def grids(rec):
    if "count" in rec:
        return rec["count"].astype("i4"), rec["expo"] * rec["meta"][2]
    p = rec["phot"]
    count = np.histogramdd(p, bins=[u, v, [1000, 3000, 7000]])[0].astype("i4")
    return count, rec["expo"] * rec["meta"][2]


def stack(samples):
    items = [grids(s) for s in samples]
    return tuple(np.sum(t, axis=0) for t in zip(*items))


def observations(key):
    return [reduce(o) for o in SETS[key]]


if __name__ == "__main__":
    import sys

    for key in sys.argv[1:]:
        for t in observations(key):
            print(t["meta"].round(3), len(t["phot"]), round(float(t["expo"].mean()), 3))
