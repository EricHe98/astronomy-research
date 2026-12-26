"""Public archive readers. All survey rows stay in the ignored data cache."""

import gzip
import time
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.constants import c
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
J = HERE.parents[1] / "data/cache/ztf-j2228"
DR4 = "1988156068027106304"
ZTF = [
    770113400025649,
    770213400031916,
    771116300026862,
    771216300048751,
    1806105400017232,
    1806205400022151,
    1807108300016267,
    1807208300019988,
]
RA, DEC = 337.11275047565357, 49.82124017627324  # propagated to 2016
PMRA, PMDEC = -4.082202166698281, -1.992754878820438
IRSA = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
ESA = "https://gea.esac.esa.int/"
OBJ = 167783371127866174


def cached(name, url, args, start, post=False):
    J.mkdir(parents=True, exist_ok=True)
    path = J / name
    if not path.exists():
        for trial in range(5):
            try:
                opt = {"data" if post else "params": args}
                r = requests.request("POST" if post else "GET", url, **opt, timeout=(25, 600))
                r.raise_for_status()
                body = r.content
                if not body.startswith(start) or b"<" in body[-8192:]:
                    raise IOError(body[:150])
                temp = path.with_suffix(".part")
                temp.write_bytes(gzip.compress(body, mtime=0) if name.endswith(".gz") else body)
                temp.replace(path)
                break
            except (requests.RequestException, OSError):
                if trial == 4:
                    raise
                time.sleep(6 * 2**trial)
    return path


def neighbours():
    query = (
        "SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,parallax,parallax_error,"
        "ruwe "
        "FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
        f"CIRCLE('ICRS',{RA},{DEC},0.004166667))"
    )
    path = cached(
        "field.csv",
        ESA + "tap-server/tap/sync",
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query),
        b"source_id,",
        True,
    )
    x = pd.read_csv(path, dtype={"source_id": str})
    assert DR4 in set(x.source_id)
    x["sep"] = np.hypot((x.ra - RA) * np.cos(np.deg2rad(DEC)), x.dec - DEC) * 3600
    return x.sort_values("sep")


def earth_delay(grid):
    # Daily geocentric interpolation used when sealing the predictions.
    t = Time(grid, format="mjd", scale="utc").tdb
    pos = (get_body_barycentric("earth", t).xyz / c).to_value("day").T
    return CubicSpline(grid, np.column_stack([t.mjd - grid, pos]), extrapolate=False)


def bjd(mjd, ra=RA, dec=DEC):
    a, d = np.deg2rad([ra, dec])
    u = [np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)]
    time = Time(mjd, format="mjd", scale="utc").tdb
    return (
        time.mjd
        - 59000
        + np.array(u) @ (get_body_barycentric("earth", time).xyz / c).to_value("day")
    )


def ground():
    rows = []
    for i, oid in enumerate(ZTF):
        path = cached(
            f"{oid}.csv",
            IRSA,
            dict(ID=str(oid), COLLECTION="ztf_dr24", FORMAT="csv"),
            b"oid,expid,hjd,mjd,",
        )
        x = pd.read_csv(path)
        assert x.oid.eq(oid).all()
        rows.append(x.assign(sid=float(i)))
    raw = pd.concat(rows)
    d = raw[raw.catflags.eq(0)].sort_values("mjd").copy().reset_index(drop=True)
    assert len(raw) == 3799 and len(d) == 3641 and d.expid.is_unique
    mid = d.mjd.to_numpy() + d.exptime.to_numpy() / 172800.0
    a, dec = np.deg2rad([RA, DEC])
    u = [1.0, np.cos(a) * np.cos(dec), np.sin(a) * np.cos(dec), np.sin(dec)]
    dt = earth_delay(np.arange(57990.0, 61404.0))(mid) @ u
    d["time"] = mid - 59000 + dt
    assert np.max(abs(bjd(mid) - d.time)) * 86400 < 0.002
    yrs = (d.mjd - 57388.0) / 365.25
    d["east"] = ((d.ra - RA + 180) % 360 - 180) * 3600 * np.cos(dec) - yrs * PMRA * 0.001
    d["north"] = (d.dec - DEC) * 3600 - yrs * PMDEC * 0.001
    d["offset"] = np.hypot(d.east, d.north)
    d["clean"] = ~(
        (d.airmass > 2)
        | (d.chi > 2)
        | (abs(d.sharp) > 0.3)
        | (d.magzprms > 0.06)
        | (d.offset > 0.5)
    )
    d["code"] = d.filtercode.map({"zg": 1, "zr": 2})
    assert d.clean.sum() == 3471 and d.code.notna().all()
    return d


def unpack(x, k=9):
    return np.stack(
        [
            np.fromstring(a[1:-1].replace("null", "nan"), sep=",")[:k]
            if isinstance(a, str)
            else np.full(k, np.nan)
            for a in x
        ]
    )


def error_table():
    """ESA DPAC/CU5 additional flux errors for individual G CCDs."""
    import zipfile

    url = (
        "https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/"
        "gaia-dr4-coefficients-for-photometric-error-renormalization.zip"
    )
    digest = "5f77c4e58643d855f63cd8d1894b8c5bfc169fa9c2eafd85fc6308885cb1fd3f"
    path = J / "dr4-errors.zip"
    if not path.is_file():
        r = requests.get(url, timeout=(30, 120))
        r.raise_for_status()
        assert sha256(r.content).hexdigest() == digest
        path.write_bytes(r.content)
    assert sha256(path.read_bytes()).hexdigest() == digest
    with zipfile.ZipFile(path) as z:
        (member,) = [s for s in z.namelist() if s.endswith("/AdditionalErrorsGccd.csv")]
        with z.open(member) as stream:
            return pd.read_csv(stream)


def gaia(equal=False, corrected=False):
    path = cached(
        "gaia.csv.gz",
        ESA + "data-server/data",
        dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY_CCD",
            ID=DR4,
            RELEASE="Gaia DR4",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            FORMAT="csv",
            VALID_DATA="false",
        ),
        b"solution_id,source_id,transit_id,",
        True,
    )
    order = pd.read_csv(path, dtype=str).sort_values("transit_id")
    assert order.source_id.eq(DR4).all() and order.transit_id.nunique() == len(order) == 108
    t, f, e = map(unpack, (order.af_obs_time, order.af_flux, order.af_flux_error))
    flags = unpack(order.phot_ccd_proc_flags, 10)[:, 1:]
    if corrected:
        assert not equal
        table = error_table()
        extra = np.interp(unpack(order.af_mag), table.gccd_mag, table.AdditionalFluxError)
        e = np.hypot(e, extra)
    if equal:
        e = np.ones_like(f)
    good = np.isfinite(t + f + e) & (e > 0) & (t > 1500) & (t < 4000)
    ct = np.full_like(t, np.nan)
    ct[good] = Time(t[good] + 2455197.5, format="jd", scale="tcb").tdb.jd - 2459000.5
    return np.stack([ct, np.where(good, f, np.nan), np.where(good, e, np.nan), flags])


def panstarrs():
    columns = (
        "objID,detectID,obsTime,expTime,filterID,ra,dec,psfFlux,psfFluxErr,"
        "psfQf,psfQfPerfect,infoFlag,infoFlag2,infoFlag3,apFlux,apFluxErr"
    )
    path = cached(
        "ps.csv",
        "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv",
        dict(objID=OBJ, columns="[" + columns + "]"),
        b"objID,",
    )
    d = pd.read_csv(path)
    assert len(d) == 68 and d.objID.eq(OBJ).all()
    return d


if __name__ == "__main__":
    print("Qualifying ZTF exposures", ground().clean.sum())
    print("Gaia transits", gaia().shape[1])
    print("Pan-STARRS detections", len(panstarrs()))
    print(neighbours().head().to_string(index=False))
