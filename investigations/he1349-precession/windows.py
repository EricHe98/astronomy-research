"""Small wavelength windows from public ESO Phase 3 products, no raw frames."""

import hashlib

import numpy as np
from archive import POS, fetch
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
VLT = EarthLocation.from_geodetic(-70.4045, -24.627, 2635)


def reduce(row):
    p = fetch(row)
    with fits.open(p) as hd:
        h = hd[0].header
        assert h["ARCFILE"] == row.file + ".fits"
        assert h["SPECSYS"] == "TOPOCENT"
        unit = hd[1].columns[0].unit
        assert unit == ("angstrom" if row.group == "bridge" else "nm")
        z = hd[1].data[0]
        wave = (10 if unit == "nm" else 1) * z["WAVE"]
        assert np.all(np.diff(wave) > 0)
        x, y = POS["J1228" if row.group == "control" else "HE"]
        sep = (
            SkyCoord(x, y, unit="deg").separation(SkyCoord(row.s_ra, row.s_dec, unit="deg")).arcsec
        )
        assert sep < 5
        t = 0.5 * (row.t_min + row.t_max)
        bc = (
            SkyCoord(x, y, unit="deg")
            .radial_velocity_correction(obstime=Time(t, format="mjd", scale="utc"), location=VLT)
            .to_value("km/s")
        )
        if "ESO QC VRAD BARYCOR" in h:
            assert abs(h["ESO QC VRAD BARYCOR"] - bc) < 0.3
        m = (
            ((wave >= 7850) & (wave <= 9180))
            if row.group in ("old", "control")
            else ((wave >= 8379) & (wave <= 8781))
        ) | ((wave >= 6520) & (wave <= 6610))
        ref = np.nanmedian(z["FLUX"][(wave > 8700) & (wave < 8770)])
        assert ref > 0
        a = np.vstack([np.round(wave[m], 5), z["FLUX"][m] / ref, z["ERR"][m] / ref, z["QUAL"][m]])
        return dict(
            file=row.file,
            group=row.group,
            mjd=t,
            obs=int(row.obs_id),
            prog=h["PROG_ID"],
            target=row.target_name,
            sep=sep,
            exposure=row.t_exptime,
            res=h["SPEC_RES"],
            bc=bc,
            sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
        ), a
