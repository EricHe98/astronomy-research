"""Independent profile test of the velocity swing on BOSS plate 7303.

Run with the original spectrum as an argument to check the archived input
rows. The default uses just the compact table beside this script.
"""

import hashlib
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

TABLE = Path(__file__).with_name("boss.csv.gz")
SHA = "f6ca6440a2f7e400cdbf543e1188917b287ede26493ae510c3650bdd1b94a54e"
IDS = [191367, 191368, 191448, 191449, 191450, 191452]
REST = [6564.614, 4862.683, 4341.684, 4102.892, 5578.887, 6365.535]


def extract(path):
    """Select native pixels, preserving rejected samples and both sky controls."""
    from astropy.io import fits

    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA
    blocks = []
    with fits.open(path) as h:
        assert [h[0].header[k] for k in ("PLATEID", "MJD", "FIBERID")] == [7303, 57013, 864]
        for j, exposure in enumerate(IDS):
            for k, lam in enumerate(REST):
                ext = h[j + (10 if k in (0, 5) else 4)]
                assert ext.header["EXPOSURE"] == exposure
                assert int(ext.header["TAI-BEG"] // 86400) == 57012 + (j >= 2)
                f = ext.data
                v = 299792.458 * (np.log(10.) * np.asarray(f["loglam"], float) - np.log(lam))
                if k >= 4:
                    v += ext.header["HELIO_RV"]
                use = abs(v) < (4000 if k < 4 else 750)
                y = f["flux" if k < 4 else "sky"]
                for i in np.flatnonzero(use):
                    blocks.append([k, j, v[i], y[i], f["ivar"][i], f["mask"][i]])
    return np.array(blocks)


def fitline(x, k, step, omit=None, masked=False):
    """A free, possibly asymmetric line shape shared by all exposures."""
    use = (x[:, 0] == k) & (x[:, 4] > 0)
    if omit is not None:
        use &= x[:, 1] != omit
    if masked:
        use &= x[:, 5] == 0
    e, v, y, w = x[use, 1:5].T.copy()
    groups = e[:, None] == np.unique(e)
    for g in groups.T:
        scale = np.median(y[g & (abs(v) > 2500)])
        y[g] /= scale
        w[g] *= scale**2
    w = np.sqrt(w)
    # Project an independent continuum level and slope from every exposure.
    q = np.linalg.qr(np.column_stack((groups, groups * v[:, None])) * w[:, None])[0]
    y *= w
    y -= q @ (q.T @ y)
    m = int(2600 / step)
    nodes = np.arange(-m, m + 1) * step

    def chi(dv):
        # Move both nights symmetrically so neither anchors the shape basis.
        a = v - np.where(e >= 2, 0.5, -0.5) * dv
        design = np.exp(-0.5 * ((a[:, None] - nodes) / (0.95 * step))**2) * w[:, None]
        design -= q @ (q.T @ design)
        b = np.linalg.lstsq(design, y, rcond=None)[0]
        r = y - design @ b
        return r @ r

    return chi


def estimate(functions):
    def loss(dv):
        return sum(f(dv) for f in functions)

    grid = np.arange(-500, 501, 25)
    j = np.argmin([loss(p) for p in grid])
    assert 0 < j < len(grid) - 1
    r = minimize_scalar(loss, bounds=(grid[j - 1], grid[j + 1]), method="bounded")
    assert r.success

    def error(sign):
        return brentq(lambda a: loss(r.x + sign*a) - r.fun - 1, 0., 300.)

    return [r.x, error(-1), error(1), loss(0) - r.fun]


def airglow(x):
    out = []
    for k in (4, 5):
        vals = []
        for j in range(6):
            v, y = x[(x[:, 0] == k) & (x[:, 1] == j), 2:4].T
            w = np.maximum(y - np.median(y[abs(v) > 300]), 0) * (abs(v) < 160)
            vals.append(np.average(v, weights=w))
        out.append(np.mean(vals[2:]) - np.mean(vals[:2]))
    return out


def replay(source=None):
    x = np.loadtxt(TABLE, delimiter=",", skiprows=1)
    if source is not None:
        np.testing.assert_allclose(x, extract(source), atol=1e-10, rtol=1e-10)
    assert len(x) == 3009 and np.isfinite(x).all()

    def models(step=300, **opts):
        return [fitline(x, k, step, **opts) for k in range(4)]

    lines = models()
    results = np.array([estimate([f]) for f in lines] + [estimate(lines)])
    np.testing.assert_allclose(results[:, 0], [-154.25, -179.17, -175.23, -205.48, -173.13], atol=.02)
    np.testing.assert_allclose(results[-1, 1:], [18.39, 18.36, 84.04], atol=.02)
    steps = [estimate(models(step))[0] for step in (140, 200, 300, 400, 550, 700)]
    deleted = [estimate(models(omit=j))[0] for j in range(6)]
    mask = estimate(models(masked=True))[0]
    sky = airglow(x)
    np.testing.assert_allclose([min(steps), max(steps), min(deleted), max(deleted), mask],
                               [-192.8, -159.17, -189.99, -163.09, -174.89], atol=.02)
    assert max(abs(np.array(sky))) < 2
    print("Hα to Hδ and joint shift (km/s), formal -/+, Δχ² vs no shift", np.round(results, 2))
    print("Step, omission, mask and sky tests", np.round([*steps, *deleted, mask, *sky], 2))
    return results


if __name__ == "__main__":
    import sys
    replay(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
