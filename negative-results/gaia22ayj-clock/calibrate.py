"""Calibration on independent light curves. The search is not given a period."""

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.timeseries import LombScargle
from astropy.utils import iers
from obtain import BENCH, C
from scipy.signal import find_peaks

iers.conf.auto_download = False


def photometry(name, pos):
    d = pd.read_csv(C / f"{name}-dr24.csv")
    coord = SkyCoord(*pos, unit="deg")
    sep = SkyCoord(d.ra.to_numpy(), d.dec.to_numpy(), unit="deg").separation(coord)
    # Match by median position of each light-curve object, never by individual
    # photocenter displacement with brightness.
    d["sep"] = sep.arcsec
    d = d[d.groupby("oid").sep.transform("median") < 2].copy()
    d = d.query("catflags == 0 and magerr > 0 and exptime > 0").sort_values("mjd").copy()
    assert not d.duplicated("expid").any()
    palomar = EarthLocation.from_geodetic(-116.8598, 33.3573, 1706)
    # On these DR24 downloads the MJD is the exposure start. Verify against
    # the independent heliocentric time column after adding half EXPTIME.
    t = Time(
        d.mjd.to_numpy() + d.exptime.to_numpy() / 172800,
        format="mjd",
        scale="utc",
        location=palomar,
    )
    d["t"] = (t.tdb + t.light_travel_time(coord)).mjd
    d["hjd_resid_s"] = (t.utc.jd - d.hjd.to_numpy()) * 86400 + t.light_travel_time(
        coord, kind="heliocentric"
    ).sec
    assert d.hjd_resid_s.abs().max() < 0.1
    return d


def blind(d):
    # Blind stationary pre-search. Standardize by object before merging bands.
    t = d.t.to_numpy()
    y = (d.mag - d.groupby("oid").mag.transform("median")).to_numpy()
    e = np.hypot(0.06, d.magerr.to_numpy())
    ls = LombScargle(t - t.min(), y, e)
    # Scan both harmonics in chunks. Only local peaks can win.
    step = 1 / (6 * np.ptp(t))
    trials = []
    for a in np.arange(72.0, 360.0, 65536 * step):
        f = a + np.arange(-1, 65537) * step
        power = sum(ls.power(h * f, method="fast", assume_regular_frequency=True) for h in [1, 2])
        k = find_peaks(power)[0]
        k = k[(f[k] >= 72) & (f[k] <= 360)]
        trials.extend(zip(power[k], f[k]))
    modes = []
    for g, freq in sorted(trials, reverse=True):
        if all(abs(freq - b) * np.ptp(t) > 1 for _, b in modes):
            modes.append((g, freq))
        if len(modes) == 5:
            break
    return [(round(float(86400 / f), 6), round(float(g), 4)) for g, f in modes]


if __name__ == "__main__":
    for name, pos in BENCH.items():
        d = photometry(name, pos)
        print(name, len(d), np.percentile(d.hjd_resid_s, [0, 50, 100]), blind(d), flush=True)
