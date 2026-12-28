"""Public photometry, separate commands for controls, training and the early test."""

import hashlib
import io
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.timeseries import LombScargle
from astropy.utils import iers
from scipy.signal import find_peaks

iers.conf.auto_download = False
HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/j0526"
SID = "282679289838317184"
POS = {
    "J0533": (83.3835417, 2.153222),
    "J0651": (102.888908, 28.739825),
    "J1539": (234.8840, 50.460778),
    "J0526": (81.5434169, 59.5792553),
}
PS = {
    "J0533": (110580833836074313, 80),
    "J0651": (142481028889298349, 72),
    "J1539": (168552348840033677, 44),
    "J0526": (179490815434365866, 52),
}
BENCH = list(POS)[:3]
PAL = EarthLocation.from_geodetic(-116.8598, 33.3573, 1706)
HALE = EarthLocation.from_geodetic(-156.257, 20.707, 3055)


def table(path, url, params, required):
    C.mkdir(parents=True, exist_ok=True)
    dest = C / path
    for i in range(5):
        try:
            if dest.exists():
                raw = dest.read_bytes()
            else:
                r = requests.get(url, params=params, timeout=110)
                r.raise_for_status()
                raw = r.content
            d = pd.read_csv(io.BytesIO(raw))
            assert set(required) <= set(d.columns) and len(d), raw[:110]
            if not dest.exists():
                dest.write_bytes(raw)
            print(path, len(d), hashlib.sha256(raw).hexdigest(), flush=True)
            return d
        except Exception:
            if i == 4 or dest.exists():
                raise
            time.sleep(2**i)


def ztf(k):
    x, y = POS[k]
    d = table(
        k + "-ztf.csv",
        "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
        {"POS": f"CIRCLE {x} {y} {2 / 3600}", "FORMAT": "csv", "COLLECTION": "ztf_dr24"},
        ["mjd", "hjd", "exptime", "oid", "magerr", "catflags"],
    )
    coord = SkyCoord(x, y, unit="deg")
    d["sep"] = SkyCoord(d.ra.to_numpy(), d.dec.to_numpy(), unit="deg").separation(coord).arcsec
    d = d[(d.groupby("oid").sep.transform("median") < 2) & d.filtercode.isin(["zg", "zr"])].copy()
    d["clean"] = (d.catflags == 0) & (d.magerr > 0) & (d.exptime > 0) & np.isfinite(d.mag)
    d = d.sort_values("mjd")
    assert not d[d.clean].duplicated("expid").any()
    t = Time(
        d.mjd.to_numpy() + d.exptime.to_numpy() / 172800, format="mjd", scale="utc", location=PAL
    )
    d["t"] = (t.tdb + t.light_travel_time(coord)).mjd
    d["hjd_resid"] = (t.utc.jd - d.hjd.to_numpy()) * 86400 + t.light_travel_time(
        coord, kind="heliocentric"
    ).sec
    assert d.hjd_resid.abs().max() < 0.1
    return d


def ps(k):
    oid, n = PS[k]
    cols = "objID,detectID,obsTime,expTime,filterID,ra,dec,psfFlux,psfFluxErr,psfQf,psfQfPerfect,infoFlag,infoFlag2,infoFlag3,apFlux,apFluxErr"
    a = table(
        k + "-ps.csv",
        "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv",
        {"objID": oid, "columns": "[" + cols + "]"},
        cols.split(","),
    )
    assert len(a) == n and a.objID.eq(oid).all() and a.detectID.is_unique
    coord = SkyCoord(*POS[k], unit="deg")
    a["sep"] = SkyCoord(a.ra.to_numpy(), a.dec.to_numpy(), unit="deg").separation(coord).arcsec
    t = Time(a.obsTime.to_numpy(), format="mjd", scale="tai", location=HALE)
    a["t"] = (t.tdb + t.light_travel_time(coord)).mjd
    a["utc"] = t.utc.mjd
    return a.sort_values("t")


def gaia(ccd=False):
    a = table(
        "af.csv" if ccd else "g.csv",
        "https://gea.esac.esa.int/data-server/data",
        {
            "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY_CCD" if ccd else "EPOCH_PHOTOMETRY",
            "ID": SID,
            "RELEASE": "Gaia DR4",
            "DATA_STRUCTURE": "DATAMODEL_GAIA",
            "FORMAT": "csv",
            "VALID_DATA": "false",
        },
        ["source_id", "transit_id"],
    )
    assert a.source_id.astype(str).eq(SID).all()
    if ccd:
        return a
    assert a.transit_id.is_unique
    a["clean"] = (
        (a.g_n_obs >= 5)
        & (a.g_flux > 0)
        & (a.g_flux_error > 0)
        & np.isfinite(a.g_mag + a.g_obs_time)
    )
    a["t"] = Time(a.g_obs_time.fillna(0).to_numpy() + 55197, scale="tcb", format="mjd").tdb.mjd
    a["mag"] = a.g_mag
    a["magerr"] = 2.5 / np.log(10) * a.g_flux_error / a.g_flux
    a["exptime"] = 40.0
    a["filtercode"] = "G"
    a["oid"] = 0
    return a.sort_values("t")


def blind(d):
    d = d[d.clean]
    t = d.t.to_numpy()
    y = (d.mag - d.groupby("oid").mag.transform("median")).to_numpy()
    e = np.hypot(0.025, d.magerr.to_numpy())
    ls = LombScargle(t - t.min(), y, e)
    step = 1 / (6 * np.ptp(t))
    peaks = []
    for lo in np.arange(60, 250, 65536 * step):
        f = lo + np.arange(-1, 65537) * step
        power = sum(ls.power(h * f, method="fast", assume_regular_frequency=True) for h in (1, 2))
        w = find_peaks(power)[0]
        take = w[(f[w] >= 60) & (f[w] <= 250)]
        ix = take[np.argsort(-power[take])[:32]]
        peaks.extend(zip(power[ix], f[ix]))
    modes = []
    for score, freq in sorted(peaks, reverse=True):
        if all(abs(freq - b) * np.ptp(t) > 1 for b, _ in modes):
            modes.append((freq, score))
            if len(modes) == 5:
                break
    return [(float(86400 / f), float(s)) for f, s in modes]


def check(k):
    b = ztf(k)
    modes = blind(b)
    c = ps(k)
    print(k, len(b), b.clean.sum(), b.hjd_resid.abs().max(), modes, len(c), flush=True)
    return modes


if __name__ == "__main__":
    import json
    import sys

    if sys.argv[1:] == ["controls"]:
        with ThreadPoolExecutor(3) as ex:
            out = dict(zip(BENCH, ex.map(check, BENCH)))
        (C / "periods.json").write_text(json.dumps(out))
    elif sys.argv[1:] == ["train"]:
        ztf("J0526")
        gaia()
        gaia(True)
    elif sys.argv[1:] == ["early"]:
        ps("J0526")
    else:
        raise SystemExit("controls | train | early")
