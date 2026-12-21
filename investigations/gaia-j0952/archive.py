"""Public DataLink and TAP requests. Photometry stays under the ignored cache."""

import gzip
import io
import time
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.time import Time

HERE = Path(__file__).resolve().parent
P = HERE.parents[1] / "data/cache/gaia-j0952"
P.mkdir(exist_ok=True, parents=True)
SID = "5432156408416880256"
TAG = "b0b64f767f00354f"
DAY = 86400.0
RA, DEC = 148.226079, -38.45184
ESA = "https://gea.esac.esa.int/"
US = "https://datalab.noirlab.edu/tap/sync"
AU = "https://api.skymapper.nci.org.au/public/tap/sync"
NSC = "159187_9925"
SM = 1099563616
MANIFEST = pd.read_csv(HERE / "sources.csv", dtype=str)


def cached(name, url, args, start, post=False):
    path = P / name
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


def download(ids, kind, name):
    args = dict(
        RETRIEVAL_TYPE=kind,
        ID=",".join(sorted(ids)),
        RELEASE="Gaia DR4",
        DATA_STRUCTURE="DATAMODEL_GAIA",
        FORMAT="csv",
        VALID_DATA="false",
    )
    path = cached(name, ESA + "data-server/data", args, b"solution_id", True)
    data = pd.read_csv(path, dtype=str)
    assert set(data.source_id) <= set(ids)
    assert not data.duplicated(["source_id", "transit_id"]).any()
    return data


def batch(name):
    part = MANIFEST[MANIFEST.batch == name]
    assert 0 < len(part) <= 50
    return download(part.source_id, "EPOCH_PHOTOMETRY_CCD", name + ".csv.gz")


def target(sid=SID):
    row = MANIFEST[MANIFEST.source_id == sid].iloc[0]
    data = batch(row.batch)
    return data[data.source_id == sid].sort_values("transit_id").reset_index(drop=True)


def images(sid):
    x = download([sid], "EPOCH_IMAGE", "image_" + sid + ".csv.gz")
    x["g_class"] = pd.to_numeric(x.g_class, errors="coerce")
    return x.set_index("transit_id")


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
    path = P / "dr4-errors.zip"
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


def series(order, corrected=False, strict=False):
    order = order.sort_values("transit_id")
    t, f, e = map(unpack, (order.af_obs_time, order.af_flux, order.af_flux_error))
    flags = unpack(order.phot_ccd_proc_flags, 10)[:, 1:]
    if corrected:
        table = error_table()
        extra = np.interp(unpack(order.af_mag), table.gccd_mag, table.AdditionalFluxError)
        e = np.hypot(e, extra)
    if not strict:
        flags[flags == 128] = 0
    good = np.isfinite(t + f + e) & (e > 0) & (t > 1500) & (t < 4000)
    ct = np.full_like(t, np.nan)
    ct[good] = Time(t[good] + 2455197.5, format="jd", scale="tcb").tdb.jd - 2459000.5
    return np.stack([ct, np.where(good, f, np.nan), np.where(good, e, np.nan), flags])


def gaia():
    z = target()
    y = (
        download([SID], "EPOCH_PHOTOMETRY", "visits.csv.gz")
        .set_index("transit_id")
        .reindex(z.transit_id)
        .reset_index()
    )
    assert len(z) == 129 and y.source_id.eq(SID).all()
    return z, y


def adql(name, sql, url=US):
    f = P / (name + ".csv")
    if not f.exists():
        for j in range(5):
            try:
                r = requests.get(
                    url,
                    params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
                    timeout=(25, 180),
                )
                r.raise_for_status()
                assert b"<" not in r.content and b"," in r.content
                table = pd.read_csv(io.BytesIO(r.content), dtype={"source_id": str})
                temp = f.with_suffix(".partial")
                table.to_csv(temp, index=False)
                temp.replace(f)
                break
            except (requests.RequestException, AssertionError, OSError):
                if j == 4:
                    raise
                time.sleep(10 * 2**j)
    return pd.read_csv(f, low_memory=False, dtype={"source_id": str})


def ground():
    cols = "objectid,measid,exposure,ccdnum,filter,mjd,ra,dec,mag_auto,magerr_auto,mag_aper1,magerr_aper1,mag_aper2,magerr_aper2,mag_aper4,magerr_aper4,fwhm,flags"
    a = adql("nsc", f"select {cols} from nsc_dr2.meas where objectid='{NSC}'")
    print("NSC", len(a), a.groupby("filter").size().to_dict(), flush=True)
    ids = ",".join(str(x) for x in sorted(set(a.measid.str.split(".").str[1].astype(int))))
    b = adql(
        "dates",
        f"select exposure,instrument,expnum,dateobs,mjd,filter,exptime,fwhm,zptype,zptermerr from nsc_dr2.exposure where expnum in ({ids})",
    )
    print(
        b[b.exposure.isin(a.exposure)].groupby(["instrument", "filter", "exptime"]).size(),
        flush=True,
    )
    g = adql(
        "neighbor",
        f"select top 90000 {cols} from nsc_dr2.meas where ra between 148.171 and 148.281 and dec between -38.495 and -38.409 and mag_auto between 14 and 22.5",
    )
    print("controls", len(g), g.objectid.nunique(), flush=True)


def southern():
    a = adql("sky", f"select * from dr4.photometry where object_id={SM}", AU)
    print("sky", len(a), a.groupby("filter").size().to_dict(), flush=True)
    if a.empty:
        return
    ids = ",".join(a.image_id.astype(str))
    b = adql("skydate", f"select * from dr4.images where image_id in ({ids})", AU)
    print(b[["image_id", "date", "exp_time"]].to_string(index=False)[:500])

    pool = adql(
        "skypool",
        "select top 400 object_id,raj2000,dej2000,g_psf,r_psf from dr4.master where raj2000 between 148.13 and 148.32 and dej2000 between -38.53 and -38.37 and g_psf between 15 and 18.8 and flags=0",
        AU,
    )
    adql(
        "skycontrol",
        f"select top 80000 object_id,image_id,filter,mag_psf,e_mag_psf,flags,imaflags,ccd from dr4.photometry where image_id in ({ids}) and object_id in ("
        + ",".join(pool.object_id.astype(str))
        + ")",
        AU,
    )


def nearby():
    data = adql(
        "dr4_positions",
        "select top 50 source_id,ra,dec,phot_g_mean_mag,bp_rp,phot_variable_flag from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',148.226079,-38.451840,.008))",
        ESA + "tap-server/tap/sync",
    )
    data["sep"] = np.hypot((data.ra - RA) * np.cos(np.deg2rad(DEC)), data.dec - DEC) * 3600.0
    return data.sort_values("sep")
