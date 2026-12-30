"""Timing from like-for-like pulsation waveforms in TESS, independent of astrometry."""

from pathlib import Path
import numpy as np
import pandas as pd
from motion import functions, L1, L2
from sky import ROOT

STEMS = {
    22: "tess2020049080258-s0022-0000000144376546-0174-s",
    49: "tess2022057073128-s0049-0000000144376546-0221-s",
}
# Epoch relative to JD 2400000.5, P, 1/2 P dP/dt (Liška et al. Table 3).
E1 = (42830.9869, 0.557657598, -1.95e-11)
E2 = (42830.9864, 0.557657477, -1.27e-11)


def delays(t, orb=L2):
    return (
        orb[4]
        * (functions(t, orb)[:, 1] + orb[1] * np.sin(np.radians(orb[3])))
        / 173.145
    )


def phase(t, ep=E2):
    t0, p, a = ep
    return 2 * (t - t0) / (p + np.sqrt(p**2 + 4 * a * (t - t0)))


def design(phi, h=12):
    a = phi[:, None] * np.arange(1, h + 1) * 2 * np.pi
    return np.column_stack((np.ones(len(a)), np.cos(a), np.sin(a)))


def coefficients(t, y, ep=E2, h=12):
    # One offset and amplitude scale per sector, normalized before this fit.
    A = design(phase(t, ep) % 1, h)
    coeff = np.linalg.lstsq(A, y, rcond=None)[0]
    return coeff


def shift(first, second, p=E2[1]):
    from scipy.optimize import minimize_scalar

    h = (len(first) - 1) // 2
    k = np.arange(1, h + 1) * 2 * np.pi / p / 86400
    a = first[1 : h + 1] + 1j * first[h + 1 :]
    b = second[1 : h + 1] + 1j * second[h + 1 :]

    # A delayed waveform with cos(phi-delta) has positive sine.
    def f(delta):
        return np.sum(abs(a * np.exp(1j * k * delta) - b) ** 2)

    return minimize_scalar(f, bounds=(-1400, 1400), method="bounded").x


def load():
    from astropy.io import fits
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation
    from astropy.utils import iers
    from astropy import units as u
    from obtain import C, download, write
    from scipy.interpolate import CubicSpline

    iers.conf.auto_download = False
    c = SkyCoord(172.45165, 30.06707, unit=u.deg)
    out = []
    for sec, stem in STEMS.items():
        f = stem + "_lc.fits"
        url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{sec:04d}/0000/0001/4437/6546/{f}"
        path = download(C / f, url, {}, b"SIMPLE")
        with fits.open(path) as ff:
            star, meta = ff[0].header, ff[1].header
            assert (
                star["TICID"] == 144376546
                and star["SECTOR"] == sec
                and meta["TIMESYS"] == "TDB"
            )
            a = ff[1].data
            t = a["TIME"].astype(float) + 56999.5
            ok = (a["QUALITY"] == 0) & np.isfinite(t + a["SAP_FLUX"] + a["PDCSAP_FLUX"])
            print(sec, len(t), ok.sum())
            t = t[ok]
            knots = np.linspace(t.min() - 1, t.max() + 1, 20)
            b = Time(
                knots,
                format="mjd",
                scale="tdb",
                location=EarthLocation.from_geocentric(0, 0, 0, "m"),
            )
            diff = (
                b.utc.mjd
                - knots
                + (
                    b.light_travel_time(c, kind="heliocentric")
                    - b.light_travel_time(c, kind="barycentric")
                ).to_value(u.day)
            )
            t = t + CubicSpline(knots, diff)(t)
            z = pd.DataFrame(
                {"mjd": t, "sector": sec, "cycle": np.floor(phase(t) + 0.5).astype(int)}
            )
            for name, key in [("sap", "SAP_FLUX"), ("pdc", "PDCSAP_FLUX")]:
                y = a[key][ok].astype(float)
                z[name] = y / np.median(y) - 1
            out.append(z)
    write(pd.concat(out, ignore_index=True), "pulses")


def compare(d, name="sap", ep=E2, h=12, groups=4, mask=None):
    rows = []
    for sec, g in d.groupby("sector"):
        t = g.mjd.values
        k = (g.cycle.values - g.cycle.min()) // groups
        y = g[name].to_numpy()
        if mask is not None:
            good = np.abs((phase(t, ep) + 0.5) % 1 - 0.5) < mask
            t, k, y = t[good], k[good], y[good]
        c = coefficients(t, y, ep, h)
        reps = np.stack(
            [coefficients(t[k != j], y[k != j], ep, h) for j in np.unique(k)]
        )
        rows.append((c, reps))
    a, b = rows
    s = shift(a[0], b[0], ep[1])
    da = np.array([shift(v, b[0], ep[1]) for v in a[1]])
    db = np.array([shift(a[0], v, ep[1]) for v in b[1]])
    return np.r_[
        s,
        np.hypot(da.std() * np.sqrt(len(da) - 1), db.std() * np.sqrt(len(db) - 1)),
        np.min(np.r_[da, db]),
        np.max(np.r_[da, db]),
    ]


def simulated():
    t = [np.arange(tt - 12, tt + 12, 120 / 86400) for tt in (58910, 59650)]
    shape = (
        lambda a: np.cos(2 * np.pi * a)
        + 0.35 * np.sin(4 * np.pi * a)
        + 0.12 * np.cos(10 * np.pi * a)
    )
    d = pd.concat(
        [
            pd.DataFrame(
                dict(
                    sector=i,
                    mjd=x,
                    cycle=np.rint(phase(x)),
                    sap=shape(phase(x - delays(x))),
                )
            )
            for i, x in enumerate(t)
        ]
    )
    return compare(d)
