"""An independent coadd, plus same-plate velocity controls for J0852+5142."""

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from boss import REST, TABLE, estimate, fitline

ROOT = Path(__file__).resolve().parent
TARGET = 867705159
SHA = "505e811d09dbd9b97db9c32846ab021ef58b01dffc0e52eb9b6381eb5a58f9a6"


def lamcut(h):
    """All native samples with weight within 4000 km/s of the Balmer lines."""
    a = h[0].header
    t = h["COADD"].data[0]
    assert a["VACUUM"] and a["HELIO"] and a["NEXP"] == 3 and a["EXPTIME"] == 5400
    assert a["PLANID"] == "HD085306N522324M02"
    assert a["LMJMLIST"] == "85246724-85246757-85246791"
    w = np.asarray(t["WAVELENGTH"], float)
    block = []
    for i, lam in enumerate(REST[:4]):
        v = 299792.458 * np.log(w/lam)
        k = (abs(v) < 4000) & (t["IVAR"] > 0)
        block.append(np.column_stack([np.full(k.sum(), i), v[k], t["FLUX"][k],
                                      t["IVAR"][k], t["ORMASK"][k]]))
    return np.vstack(block)


def measure(x):
    """Profile the linear continuum and nonnegative absorption at each trial speed."""
    grid = np.arange(-750., 751., 2.)
    curves = []
    for k in range(4):
        v, f, w, mask = x[x[:, 0] == k, 1:].copy().T
        assert not mask.any() and len(v) >= 79
        y = f * np.sqrt(w)
        X = np.column_stack([v/4000, np.ones_like(v)])
        Q = np.linalg.qr(X * np.sqrt(w)[:, None])[0]
        y -= Q @ (Q.T @ y)
        dv = v - grid[:, None]
        scores = []
        for width in (80, 120, 180, 270, 400, 600, 900, 1300, 1800, 2500, 3500):
            z = (dv / width)**2
            G = (1/(1+z) + .16/(1+10*z)) * np.sqrt(w)
            G -= (G @ Q) @ Q.T
            scores.append(np.minimum(0, G @ y)**2 / (G * G).sum(1))
        curves.append(np.max(scores, axis=0))

    def peak(score):
        j = np.argmax(score)
        assert 0 < j < len(grid) - 1
        left, center, right = score[j-1:j+2]
        curvature = (2*center-right-left)/8
        return grid[j] + (right-left)/(8*curvature), curvature**-.5

    full = sum(curves)
    return grid, full, np.array([peak(full), peak(curves[0]), peak(sum(curves[1:]))])


def visit():
    # LMJMLIST is truncated local start minutes. The total integration is 5400 s.
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    src = SkyCoord(133.22026, 51.712978, unit="deg")
    site = EarthLocation.from_geodetic(117.58, 40.39, 960.)
    starts = np.array([85246724., 85246757., 85246791.])/1440 - 8/24
    tt = Time(starts + 900/86400, format="mjd", scale="utc", location=site)
    helio = src.radial_velocity_correction("heliocentric", obstime=tt).to_value("km/s")
    bary = src.radial_velocity_correction("barycentric", obstime=tt).to_value("km/s")
    assert abs(helio.mean() - 14.96602) < .03 and max(abs(helio-bary)) < .01
    return (tt.tdb + tt.light_travel_time(src)).mjd


def transfer(x, results, y, sigma, bias, scatter, grid, shape):
    from forecast import local_curve

    t = visit()
    x = x[x.site != "I"]
    out = []
    for row in results["all"][:2]:
        predict = local_curve(x, row["P"], 12)
        wt, center, var = predict(t, 1800, np.ones(3)/3)
        mu = wt @ center
        sd = np.sqrt(wt @ (var + (center-mu)**2))
        costs = []
        print("Velocity and model uncertainty", round(mu, 2), round(sd, 2))
        for zero, floor in ((bias, scatter), (0, 25), (0, 50)):
            residual = (y-zero-mu)/np.sqrt(sigma**2 + floor**2 + sd**2)
            print("Offset scale, residual in standard errors", round(floor, 2), round(residual, 2))
            # Discovery fits exclude LAMOST. Integrate the actual profile, not a Gaussian extrapolation.
            diff = (grid - center[:,None] - zero)
            var0 = (var + floor**2)[:, None]
            prob = np.exp(-0.5*diff**2/var0)/np.sqrt(2*np.pi*var0)
            costs.append(wt @ (prob @ np.exp(0.5*(shape-shape.max()))))
        out.append(costs)
    ratios = np.divide(*out)
    print("LAMOST averaged profile ratios", ratios)
    return ratios


def check_raw(folder, obs, x, digest):
    from astropy.io import fits

    p = folder / f"lamost{obs}.fits"
    assert hashlib.sha256(p.read_bytes()).hexdigest() == digest
    with fits.open(p) as h:
        assert h[0].header["OBSID"] == obs
        np.testing.assert_allclose(lamcut(h), x, rtol=1e-7, atol=1e-6)


def replay(data, results, folder=None):
    cat = pd.read_csv(ROOT / "controls.csv", dtype={"source_id": str, "gaia_source_id": str})
    good = ((cat.sep < 2) & (cat.ruwe < 1.4) & (cat.non_single_star == 0)
            & (cat.rv_nb_transits >= 5) & (cat.rv_chisq_pvalue.fillna(1) >= .01)
            & (cat.radial_velocity_error > 0) & (cat.radial_velocity_error <= 10))
    assert len(cat) == 187 and good.sum() == 27
    assert np.array_equal(cat.accept, good & (cat.fmask == 0))
    assert cat.accept.sum() == 22 and not cat.loc[cat.obsid // 1000 == 867705, "accept"].any()
    with np.load(ROOT / "lamost.npz") as pixels:
        obs = pixels["obsid"]
        x = np.column_stack([pixels[k] for k in ("line", "v", "flux", "ivar", "mask")])
    res = []
    for row in cat[cat.radial_velocity.notna()].itertuples():
        u = x[obs == row.obsid]
        if folder is not None:
            check_raw(folder, row.obsid, u, row.sha256)
        fit = measure(u)[2]
        shifts = fit[:, 0] - row.radial_velocity
        if row.accept:
            res.append(shifts)
        if row.obsid // 1000 == 867705:
            print("Same spectrograph, excluded", row.obsid, np.round(shifts, 2))
    bias = np.median(res, axis=0)
    sd = np.std(res, axis=0, ddof=1)
    np.testing.assert_allclose(bias, [-5.62, .41, -16.01], atol=.02)
    np.testing.assert_allclose(sd, [12.07, 15.31, 13.20], atol=.02)
    print("Control medians and scatter, all/red/blue", np.round(bias, 2), np.round(sd, 2))

    target = x[obs == TARGET]
    if folder is not None:
        check_raw(folder, TARGET, target, SHA)
    grid, shape, fit = measure(target)
    np.testing.assert_allclose(fit, [[51.38, 31.07], [49.71, 49.43], [52.47, 39.97]], atol=.02)
    print("LAMOST target, all/red/blue", np.round(fit, 2))
    ratios = transfer(data, results, *fit[0], bias[0], sd[0], grid, shape)
    np.testing.assert_allclose(ratios, [15084, 768, 24.36], rtol=.003)

    # Compare the same star rather than assuming that the field controls
    # share the white dwarf's absorption profile. Fit each BOSS night in turn.
    boss = np.loadtxt(TABLE, delimiter=",", skiprows=1)
    other = np.column_stack([target[:, 0], np.full(len(target), 6), target[:, 1:]])
    shifts = []
    for second in (False, True):
        first = boss[(boss[:, 1] >= 2) == second].copy()
        first[:, 1] -= 4 * second  # index < 2 for every BOSS exposure
        pair = np.vstack([first, other])
        fits = [estimate([fitline(pair, j, step) for j in range(4)])[0]
                for step in (140, 200, 300, 400, 550, 700)]
        shifts.append([min(fits), max(fits)])
    np.testing.assert_allclose(shifts, [[-32.83, 19.22], [169.66, 206.85]], atol=.02)
    print("LAMOST minus BOSS on the two dates, shape ranges", np.round(shifts, 2))
    return fit[0]


if __name__ == "__main__":
    import json
    import sys

    replay(pd.read_csv(ROOT / "epochs.csv"), json.loads((ROOT / "checks.json").read_text()),
           Path(sys.argv[1]) if len(sys.argv) > 1 else None)
