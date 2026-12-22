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
                use_post = post and trial % 2 == 1
                opt = {"data" if use_post else "params": args}
                r = requests.request("POST" if use_post else "GET", url, **opt, timeout=(25, 300))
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


def ccd_group(ids, name):
    """Keep a fixed manifest. Retry a disconnected transfer in smaller pieces."""
    dest = P / (name + ".csv.gz")
    kind = "EPOCH_PHOTOMETRY_CCD"
    if dest.exists() or len(ids) <= 5:
        try:
            data = download(ids, kind, dest.name)
        except (
            requests.ConnectionError,
            requests.Timeout,
            requests.exceptions.ChunkedEncodingError,
        ):
            if len(ids) == 1 or dest.exists():
                raise
        else:
            if set(data.source_id) != set(ids):
                raise ValueError(f"Incomplete CCD response for {name}. Inspect {dest}.")
            return data
    # Preserve the original five-source cache names. Recursively split only
    # after cached() has exhausted its connection retries on a small request.
    step = 5 if len(ids) > 5 else (len(ids) + 1) // 2
    chunks = [ccd_group(ids[j : j + step], f"chunk_{name}_{j}") for j in range(0, len(ids), step)]
    body = pd.concat(chunks, ignore_index=True).to_csv(index=False, lineterminator="\n")
    temp = dest.with_suffix(".part")
    temp.write_bytes(gzip.compress(body.encode(), mtime=0))
    temp.replace(dest)
    return download(ids, kind, dest.name)


def batch(name):
    part = MANIFEST[MANIFEST.batch == name]
    assert 0 < len(part) <= 50
    return ccd_group(sorted(part.source_id), name)


def target(sid=SID):
    row = MANIFEST[MANIFEST.source_id == sid].iloc[0]
    # A one-source GET allows a clean candidate replay while large batches queue.
    if sid == SID and not (P / (row.batch + ".csv.gz")).exists():
        data = download([SID], "EPOCH_PHOTOMETRY_CCD", "EPOCH_PHOTOMETRY_CCD.csv.gz")
    else:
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


def prior_work():
    """Repeat the DR4 source and variability cross-identification without TAP."""
    import pyarrow.parquet as pq

    # HEALPix root face 9, then quadrants 1,2,3 for this source.
    h = int(SID) >> 35
    assert h >> 24 == 9 and [(h >> i) & 3 for i in [22, 20, 18]] == [1, 2, 3]
    rows = {}
    for name, digests in {
        "XpSummary": ["b6de8a426a11f6a74ecf0c1f59085f667125ce14179715f0a056166749430ecf"],
        "VariSummary": ["ab81934e3002e8aa87dcec6cc8e7047b069af761bdc493f8554676b7297899e9"],
        "VariGvdClassifierFeature": [
            "b69090d357d7aa94b5c2e82544f9d2445577371b83a597b6f99e1b8163b12fad"
        ],
        "VariUnsupervised": ["41335d2dba80996d32e7ced589d50a0465e6a26cc9660560027465dbc4cf9b23"],
        "VariClassifierResult": [
            "ced2da951e36f92ab593b829bb11a5418c5f931596ddbc903f26f76ba672e5f6"
        ],
        "VariClassifierFeature": [
            "668bc9b6471ddd858cb3b7b0eabc070bb281138296da8be0879ac36c1db6b9ea"
        ],
        "VariEclipsingBinary": ["325277655bcef4e9256b3eb04a60e4bfdedbed76fecbdc3449e219e8b1b88e03"],
        "VariShortTimescale": ["7ca7f39ffa0ac036ab46efceebac5d231946cac91472432bc241321cd2531d34"],
        "VariRotationModulation": [
            "5930a0bcbffc73fe3173795c8c99d747d2752389179382af054bb95922844552"
        ],
        "GaiaSource": [
            "6b80a60900bbcba51713787a5b97eb7b7875fb4dd03246ef003c2238db2ddb17",
            "f96c2561ee2a5f4ba032aa3b2c98597f8f5c5a57b3650b4d2306aa40830a7af3",
        ],
    }.items():
        base = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
        base += (
            {"GaiaSource": "", "XpSummary": "Spectroscopy/"}.get(name, "Variability/")
            + name
            + "/data/region=9123/sector_001/"
        )
        pieces = []
        for i, expected in enumerate(digests, 1):
            path = P / f"{name}_9123_001_{i:03d}.parquet"
            if not path.exists():
                with requests.get(base + path.name, stream=True, timeout=(30, 180)) as response:
                    response.raise_for_status()
                    temp = path.with_suffix(".partial")
                    with temp.open("wb") as f:
                        for part in response.iter_content(1024 * 512):
                            f.write(part)
                    temp.replace(path)
            assert sha256(path.read_bytes()).hexdigest() == expected
            pieces.append(pq.read_table(path, filters=[("source_id", "=", int(SID))]).to_pandas())
        table = pd.concat(pieces, ignore_index=True)
        print(name, len(table))
        if len(table):
            assert len(table) == 1
            table.to_csv(P / ("priority-" + name + ".csv"), index=False)
            rows[name] = table
    print(rows["VariSummary"][["num_selected_g_fov", "time_duration_g_fov", "range_mag_g_fov"]])
    print(
        rows["VariClassifierResult"][["classifier_best_class_name", "classifier_best_class_prob"]]
    )
    print(rows["VariClassifierFeature"][["ls_frequency", "model_frequency"]])
    print(rows["GaiaSource"][["parallax", "parallax_error", "pmra", "pmdec", "ruwe"]])
    print(rows["XpSummary"].filter(regex="n_transits|n_relevant_bases|spec_proc_flag"))


def xray_file(tile, band, kind):
    """eRASS1 German sky, pipeline 010, mirrored by NASA. Verify compressed bytes."""
    hashes = {
        ("150129", "024", "UpperLimitTab"): "eb4ad3d1d1721b5a3a7095b3403dac76eaae7cf65b83db2adcf0ba9b5e37be68",
        ("150129", "023", "UpperLimitTab"): "14a0394adce49b98ebdb7498aa2d4f705f8f866a267d44a73e338263ddd2ee14",
        ("194120", "024", "UpperLimitTab"): "caba125dd4e7ec304f47b8396665da22b0140ebf91d1e6843e9130910432a65d",
        ("194120", "023", "UpperLimitTab"): "fc88d151f6c2faf2bfdaa6eea3f72be676b37389af7193631098e692d5e146bc",
        ("150129", "024", "Image"): "d4a26970d6eb82531dcd79ca19da7d25fe3f15cbc58eb469eaa2842326d3af6e",
        ("150129", "023", "Image"): "bd13b1fe56e0d8cc78971166f35c832b7a045de11d9f24f632ef89b809759a42",
        ("150129", "024", "ExposureMap"): "cc7a053f0e47556fb4a19d28afc84fd8457228b928b3ab77219b4a9064ad024d",
        ("150129", "023", "ExposureMap"): "f78b65ec2bab21e9a5177d9fbf1a7c59fd430f9883277b2be31857d01a5ae35f",
    }
    base = "https://heasarc.gsfc.nasa.gov/FTP/srg/data/erosita/erass1/obs/"
    group = {"UpperLimitTab": "UPP", "Image": "EXP", "ExposureMap": "DET"}[kind]
    path = P / f"em01_{tile}_{band}_{kind}_c010.fits.gz"
    digest = hashes[tile, band, kind]
    if not path.exists():
        url = f"{base}{tile[3:]}/{tile[:3]}/{group}_010/{path.name}"
        with requests.get(url, stream=True, timeout=(30, 240)) as r:
            r.raise_for_status()
            tmp = path.with_suffix(".partial")
            with tmp.open("wb") as f:
                for chunk in r.iter_content(524288):
                    f.write(chunk)
            assert sha256(tmp.read_bytes()).hexdigest() == digest
            tmp.replace(path)
    assert sha256(path.read_bytes()).hexdigest() == digest
    return path


def xray_cones(centers):
    """Keep every source within two arcminutes of either position, including the control."""
    from astropy.coordinates import SkyCoord
    from astropy.table import Table

    where = " OR ".join(
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{s.ra.deg:.9f},{s.dec.deg:.9f},0.03333333333))"
        for s in centers.values()
    )
    rows = []
    for table in ("erass1main", "erass1hard"):
        path = P / (table + "_field.xml")
        if not path.exists():
            url = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
            sql = f"SELECT * FROM {table} WHERE {where}"
            args = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=sql)
            r = requests.get(url, params=args, timeout=(30, 150))
            r.raise_for_status()
            assert b'QUERY_STATUS" value="OK"' in r.content
            Table.read(io.BytesIO(r.content), format="votable")
            path.write_bytes(r.content)
        t = Table.read(path, format="votable").to_pandas()
        for row in t.sort_values("name").itertuples():
            at = SkyCoord(row.ra, row.dec, unit="deg")
            sep, key = min((at.separation(s).arcsec, k) for k, s in centers.items())
            assert sep < 120.01
            rows.append(dict(table=table, field=key, name=row.name, arcsec=sep,
                             position_error_arcsec=row.error_radius,
                             likelihood=row.b0_detect_likelihood))
        assert any(d["table"] == table and d["field"] == "EX Hya" and d["arcsec"] < 10
                   for d in rows)
    return rows


WFI = P / "wfi"


def wfi_manifest():
    WFI.mkdir(exist_ok=True, parents=True)
    for label, query in [
        (
            "wfi",
            "SELECT TOP 100 * FROM dbo.raw WHERE instrument='WFI' AND mjd_obs BETWEEN 55279.117 AND 55279.22 AND dp_cat='SCIENCE'",
        ),
        (
            "cal",
            "SELECT dp_id,filter_path,dp_type,access_url,access_estsize,exposure,mjd_obs,ob_name,tpl_id FROM dbo.raw WHERE instrument='WFI' AND mjd_obs BETWEEN 55277.9 AND 55279.9 AND dp_cat='CALIB' AND filter_path='White' ORDER BY mjd_obs",
        ),
    ]:
        path = P / "foot_wfi.csv" if label == "wfi" else WFI / "cal.csv"
        if not path.exists():
            r = requests.get(
                "https://archive.eso.org/tap_obs/sync",
                params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query),
                timeout=(30, 240),
            )
            r.raise_for_status()
            path.write_bytes(r.content)
    q = pd.read_csv(P / "foot_wfi.csv").sort_values("mjd_obs")
    s = q[q.filter_path.eq("White")].copy()
    assert len(s) == 80 and np.array_equal(s.tpl_expno, np.arange(1, 81))
    assert (
        sha256(("\n".join(s.dp_id)).encode()).hexdigest()
        == "ab0f07e98dcb6df08a10f9ee318e6bb24c2dfbf38df5a5779b446e73c0729414"
    )
    c = pd.read_csv(WFI / "cal.csv").sort_values("mjd_obs")
    c = c[c.mjd_obs.between(55278.8, 55279.5)].copy()
    assert c.dp_type.tolist() == ["FLAT,SCREEN"] * 5 + ["FLAT,SKY"] * 5 + ["BIAS"] * 10
    c["tpl_expno"] = np.arange(81, 101)
    return pd.concat([s, c], ignore_index=True)


def wfi_get(r):
    f = WFI / f"{r.tpl_expno:02d}.fits.Z"
    if f.exists():
        return
    tmp = f.with_suffix(".part")
    for k in range(4):
        try:
            with requests.get(r.access_url, stream=True, timeout=(25, 240)) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as dst:
                    for chunk in resp.iter_content(1048576):
                        dst.write(chunk)
                size = tmp.stat().st_size
                assert (
                    int(resp.headers["Content-Length"]) == size and size // 1000 == r.access_estsize
                )
                assert r.dp_id in resp.headers["Content-Disposition"]
                tmp.replace(f)
                print(r.tpl_expno, r.dp_id, size, flush=True)
                return
        except (requests.RequestException, OSError, AssertionError):
            if k == 3:
                raise
            time.sleep(30 * (k + 1))


def wfi_read(i):
    import shutil
    import subprocess

    from astropy.io import fits

    gz = shutil.which("gzip") or r"C:\Program Files\Git\usr\bin\gzip.exe"
    f = WFI / f"{i:02d}.fits.Z"
    with f.open("rb") as src:
        raw = subprocess.run([gz, "-dc"], stdin=src, stdout=subprocess.PIPE, check=True).stdout
    return fits.open(io.BytesIO(raw), memmap=False)


def wfi_chip(i):
    import json

    chip = WFI / f"{i:02d}.npy"
    rec = WFI / f"{i:02d}.json"
    if not rec.is_file():
        with wfi_read(i) as hd:
            assert len(hd) == 9 and all(h.verify_checksum() == h.verify_datasum() == 1 for h in hd)
            assert hd[5].name == "WIN1.CHIP8.OUT1" and hd[5].shape == (4128, 2142)
            hdr = hd[0].header
            assert hdr["ESO INS FILT1 NAME"] == "White" and (i > 80 or hdr["ESO TPL EXPNO"] == i)
            info = dict(
                i=i,
                name=hdr["ARCFILE"],
                date=hdr["DATE-OBS"],
                mjd=hdr["MJD-OBS"],
                dt=hdr["EXPTIME"],
                air=hdr.get("ESO TEL AIRM START"),
                digest=sha256((WFI / f"{i:02d}.fits.Z").read_bytes()).hexdigest(),
            )
            np.save(chip, hd[5].data)
            rec.write_text(json.dumps(info))
    return np.load(chip), json.loads(rec.read_bytes())


def lpc_panel():
    a = pd.read_parquet(
        P / "GaiaSource_9123_001_001.parquet",
        columns="source_id ra dec pmra pmdec parallax pseudocolour ref_epoch bp_rp ruwe phot_g_mean_mag astrometric_params astrometric_n_good_obs_al".split(),
    )
    a.index = a.source_id.map(str)
    a["r"] = np.hypot((a.ra - RA) * np.cos(np.deg2rad(DEC)), a.dec - DEC)
    ok = (
        (a.phot_g_mean_mag - 20).abs().lt(0.35)
        & a.bp_rp.abs().lt(0.4)
        & (a.index != SID)
        & a.astrometric_params.eq(a.loc[SID, "astrometric_params"])
    )
    return a.loc[[SID]], a[ok].sort_values("r")


def lpc_data():
    a, b = lpc_panel()
    ids = b.index[:64].tolist()
    assert len(ids) == 64
    sets = {}
    for i in range(0, len(ids), 4):
        stars = ids[i : i + 4]
        name = f"lpc_ref_{i:02d}.csv.gz"
        f = download(stars, "EPOCH_ASTROMETRY", name)
        assert set(f.source_id) == set(stars)
        sets.update(dict(list(f.groupby("source_id"))))
    sets[SID] = download([SID], "EPOCH_ASTROMETRY", "lpc_candidate.csv.gz")
    return sets, pd.concat([a, b.iloc[:64]])


if __name__ == "__main__":
    import sys

    if "wfi" in sys.argv:
        for row in wfi_manifest().itertuples():
            wfi_get(row)
            wfi_chip(row.tpl_expno)
    else:
        prior_work()
