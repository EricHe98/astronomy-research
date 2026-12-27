"""Rebuild public TESS and spectroscopy evidence. Always work from this directory."""

import hashlib
import re
import time
from pathlib import Path

import pandas as pd
import requests

C = Path("../../data/cache/v907")
C.mkdir(exist_ok=True, parents=True)


def fetch(name, url, params=None, timeout=240):
    p = C / name
    if not p.exists():
        for j in range(4):
            try:
                r = requests.get(url, params=params, timeout=(25, timeout))
                r.raise_for_status()
                if r.content.startswith(b"<") or len(r.content) < 200:
                    raise ValueError(r.content[:100])
                p.write_bytes(r.content)
                break
            except (ValueError, requests.RequestException):
                if j == 3:
                    raise
                time.sleep(2 ** (j + 1))
    return p


def cut(s, bench):
    ra, dec = B if bench else V
    n = 11 if bench else 17
    return fetch(
        ("b" if bench else "v") + str(s) + ".zip",
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        dict(ra=ra, dec=dec, sector=s, x=n, y=n, units="px"),
    )


def qlp(s):
    return fetch(
        "qlp%d.fits" % s,
        "https://mast.stsci.edu/api/v0.1/Download/file/",
        dict(
            uri="mast:HLSP/qlp/s%04d/0000/0002/6103/0551/hlsp_qlp_tess_ffi_s%04d-0000000261030551_tess_v01_llc.fits"
            % (s, s)
        ),
    )


def digest(a):
    h = hashlib.sha256()
    for row in a:
        z = np.array(row, dtype="<f8", copy=True)
        z[np.isnan(z)] = np.nan
        h.update(str(z.shape).encode())
        h.update(z.tobytes())
    return h.hexdigest()


import io
import zipfile

import numpy as np
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

V = (269.23150855, -34.75033977)
B = (316.109369, 51.225478)


def ff(s, bench=False):
    with zipfile.ZipFile(cut(s, bench)) as z:
        f = next(n for n in z.namelist() if n.endswith(".fits"))
        with fits.open(io.BytesIO(z.read(f))) as h:
            d = h[1].data
            coord = B if bench else V
            assert f"s{s:04}" in f
            wcs = WCS(h[2].header)
            x, y = map(float, wcs.world_to_pixel_values(*coord))
            t0 = d["TIME"].astype(float) - d["TIMECORR"]
            good = np.isfinite(t0)
            tt = Time(t0[good] + 56999.5, format="mjd", scale="tdb")
            t = t0.copy()
            t[good] += (
                get_body_barycentric("earth", tt).xyz.value.T
                @ SkyCoord(*coord, unit="deg").cartesian.xyz.value
                * 499.004784
                / 86400
            )
            flux = d["FLUX"].astype(float)
            return (
                t + 57000,
                flux,
                x,
                y,
                d["QUALITY"],
                d["TIME"] + 57000,
                digest([d["TIME"], d["TIMECORR"], d["QUALITY"], flux]),
            )


def rates(s, bench=False):
    t, f, x, y, q, ffitime, sha = ff(s, bench)
    Y, X = np.indices(f.shape[1:])
    D = np.hypot(X - x, Y - y)
    window = 4.1 if bench else 6.0
    sky = np.nanmedian(f[:, D > window], 1)
    f -= sky[:, None, None]
    rows = []
    for r in [1.9, 1.4, 2.7] if bench else [2.55, 1.75, 3.55]:
        m = D < r
        fl = f[:, m].sum(1)
        rows.append(fl)
        if len(rows) == 1:
            cx = f[:, m] @ (X[m] - x) / fl
            cy = f[:, m] @ (Y[m] - y) / fl
    tqlp = np.full(len(t), np.nan)
    fq = tqlp.copy()
    if not bench:
        d = fits.getdata(qlp(s))
        ids = np.searchsorted(d["TIME"] + 57000, t)
        ids = np.clip(ids, 0, len(d) - 1)
        ok = abs(d["TIME"][ids] + 57000 - t) < 0.0005
        tqlp[ok] = d["TIME"][ids[ok]] + 57000
        fq[ok] = np.where(d["QUALITY"][ids[ok]] == 0, d["SAP_FLUX"][ids[ok]], np.nan)
    return np.array([t, *rows, cx, cy, sky, q, tqlp, fq, ffitime]), sha


def article(n):
    from pypdf import PdfReader

    p = fetch(n + ".pdf", "https://arxiv.org/pdf/" + n)
    return "\n".join(page.extract_text() for page in PdfReader(p).pages)


def rvrows():
    a = article("2302.04613").split("Table A1. Radial velocities")[-1]
    rows = [s.replace("–", "nan").split() for s in a.splitlines() if re.match("^59[0-9]{3}\\.", s)]
    return np.array(rows, dtype=float)


def spec():
    n = "EPOCH_PARAMETERS_RVS_DOUBLE"
    fetch(
        n + ".zip",
        "https://gea.esac.esa.int/data-server/data",
        dict(
            RETRIEVAL_TYPE=n,
            ID="4042267470644838784",
            RELEASE="Gaia DR4",
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            VALID_DATA="false",
        ),
        timeout=120,
    )
    fetch(
        "nss_multiple_orbits.csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        dict(
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            QUERY="SELECT * FROM gaiadr4.nss_multiple_orbits WHERE source_id = 4042267470644838784",
        ),
    )
    g = pd.read_csv(C / "EPOCH_PARAMETERS_RVS_DOUBLE.zip", compression=None)
    ga = pd.read_csv(C / "nss_multiple_orbits.csv").iloc[0]
    assert (g.source_id == 4042267470644838784).all() and ga.source_id == 4042267470644838784
    assert len(g) == 27 and g.rv_validity_flag_primary.all() and g.rv_validity_flag_secondary.all()
    t = g.obs_time_rv.to_numpy() + 55197.5
    a, b = g.radial_velocity_primary.to_numpy(), g.radial_velocity_secondary.to_numpy()
    sw = g.is_reordered.eq(True).to_numpy()
    u, v = g.radial_velocity_primary_error.to_numpy(), g.radial_velocity_secondary_error.to_numpy()
    gt = Time(t + 2400000, format="jd", scale="tcb").tdb.jd - 2400000
    r = np.array(
        [
            gt,
            np.ones(len(t)),
            np.where(sw, a, b),
            np.where(sw, u, v),
            np.where(sw, b, a),
            np.where(sw, v, u),
            g.covariance_v1_v2.to_numpy(),
            g.is_reordered.notna(),
        ]
    ).T
    c = rvrows()
    cc = np.array(
        [
            c[:, 0] + 69.184 / 86400,
            np.zeros(len(c)),
            c[:, 1],
            c[:, 2],
            c[:, 3],
            c[:, 4],
            np.zeros(len(c)),
            np.isfinite(c[:, 3]),
        ]
    ).T
    catalog = np.array(
        [
            ga.period2,
            ga.t_periastron2,
            ga.eccentricity2,
            ga.arg_periastron2,
            ga.semi_amplitude_primary2,
        ]
    )

    assert c.shape == (66, 5)
    return dict(rv=np.vstack([r, cc]), catalog=catalog)


def known():
    text = article("2410.01711")
    table = text.split("Eclipse Times for the Inner Binary in TIC 290061484, extracted")[-1]
    z = np.asarray(re.findall(r"(60[0-9]{3}\.\d{5})\s+(\d+\.\d)\s+(0\.\d{5})", table), float)
    assert len(z) == 58
    return z
