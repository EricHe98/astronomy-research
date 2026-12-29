"""Public raw exposures from Keck Observatory Archive, by position and setup."""

import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

C = Path("../../data/cache/pinwheel/keck")


def roster(instrument):
    C.mkdir(exist_ok=True, parents=True)
    assert instrument in ["lris", "nirspec"]
    p = C / ("field" + instrument + ".csv")
    if not p.exists():
        sql = (
            "select * from koa_"
            + instrument
            + " where 1=contains(point('ICRS',ra,dec),circle('ICRS',270.51718,-23.62838,0.016))"
        )
        r = requests.get(
            "https://koa.ipac.caltech.edu/TAP/sync",
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
            timeout=100,
        )
        r.raise_for_status()
        p.write_bytes(r.content)
    d = pd.read_csv(p)
    d = d[d.koaimtyp.eq("object")].copy()
    d["night"] = d.koaid.str[3:11]
    if instrument == "lris":
        d = d[
            d.koaid.str.startswith("LR.")
            & (d.ttime >= 100)
            & (d.slitname == "long_0.7")
            & d.night.between("20010101", "20081231")
        ]
    else:
        d = d[
            d.koaid.str.startswith("NS.")
            & (d.targname.eq("WR 104") | d.object.eq("WR 104"))
            & (d["filter"] == "NIRSPEC-1")
            & d.night.between("20040101", "20091231")
        ]
    return d.sort_values("koaid").reset_index(drop=True)


def raw(row):
    p = C / row.koaid
    if not p.exists():
        for retry in range(4):
            try:
                url = (
                    "https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?return_mode=json&filehand="
                    + row.filehand
                )
                r = requests.get(url, timeout=(25, 125))
                r.raise_for_status()
                assert r.content.startswith(b"SIMPLE") and len(r.content) % 2880 == 0
                p.write_bytes(r.content)
                break
            except (requests.RequestException, AssertionError):
                if retry == 3:
                    raise
                time.sleep(4 + retry * 5)
    return p


from scipy.ndimage import median_filter


def trace(z):
    # Quadratic fit to the trace in 19 wavelength slices.
    t = np.arange(100, 946, 45)
    loc = []
    for i in t:
        a = np.median(z[:, i - 15 : i + 15], axis=1)
        y = np.argmax(median_filter(a, 3)[100:-100]) + 100
        w = np.arange(y - 8, y + 9)
        sig = np.maximum(0, a[w] - np.median(a))
        loc.append(np.average(w, weights=sig))
    mask = np.ones(len(t), bool)
    for it in range(4):
        if mask.sum() < 10:
            raise ValueError("trace failed")
        c = np.polynomial.Polynomial.fit(t[mask], np.array(loc)[mask], 2)
        dev = np.abs(c(t) - loc)
        mask = dev < max(2, 4 * np.median(dev))
    return c, dev[mask].max()


def extract(p):
    ir = p.name.startswith("NS")
    z, h = fits.getdata(p, header=True, do_not_scale_image_data=True)
    assert h["KOAID"] == p.name
    z = z.astype(float) * h.get("BSCALE", 1) + h.get("BZERO", 0)
    if ir:
        z = z.T
        c, err = trace(z)
        t = np.rint(c(np.arange(z.shape[1]))).astype(int)
        aper = 6
    else:
        # LRIS data are cutouts centred in y, nodded by ~10 pixels.
        k = z.shape[1] // 2
        a = np.median(z[:, k : k + 360], axis=1)
        t = np.full(z.shape[1], np.argmax(median_filter(a, 3)[400:600]) + 400)
        aper = 4
        err = 0.0
    dx = np.arange(-35, 36)
    cut = z[dx[:, None] + t, np.arange(z.shape[1])]
    sky = np.median(cut[abs(dx) > 16], axis=0)

    def counts(r):
        return median_filter((cut[abs(dx) <= r] - sky).sum(0), 3)

    s = counts(aper)
    if ir:
        # He I at 10830 and the C III complex are ~532 columns apart.
        x0 = np.argmax(median_filter(s, 7)[685:822]) + 685 - 532
        # Receiver position shifts slightly between nods.
        centre = np.argmax(median_filter(s, 7)[x0 - 12 : x0 + 13]) + x0 - 12
        extent = 43
    else:
        # [O I] 5577.34 sky anchor at the star, 0.64 A/sample.
        emission = median_filter(sky, 3) - median_filter(sky, 35)
        centre = np.argmax(emission[915:1440]) + 915 + 185
        if emission[centre - 185] < 30:
            raise ValueError("No reliable [O I] anchor in " + p.name)
        extent = 80
    sl = slice(centre - extent, centre + extent + 1)
    mid = cut[abs(dx) <= aper, sl]
    clipped = 0 if ir else np.sum(mid[:, extent - 40 : extent + 41] >= 65534)
    row = dict(
        clip=clipped,
        key=p.name,
        night=p.name[3:11],
        band=p.name[:2],
        xc=centre,
        yc=t[centre],
        peak=np.percentile(mid, 99.5) / h.get("COADDS", 1),
        counts=np.median(s[sl]),
        error=err,
        slit=h.get("ROTPOSN"),
        mode=h.get("ROTMODE"),
        pa=h.get("POSANGLE", np.nan),
        ut=h.get("UTC"),
        exp=h.get("ELAPTIME"),
    )
    return row, np.stack([counts(r)[sl] for r in (aper, aper - 2, aper + 3)])


def measurements(files):
    out = []
    spectra = {}
    for p in sorted(files):
        row, f = extract(p)
        out.append(row)
        spectra[p.name] = f
    return pd.DataFrame(out), spectra


def ew(f, ir=False, alternate=False):
    # Positive means emission. Use wings on both sides of the complex.
    if ir:
        a, b, c, disp = (16, 23, 33, 2.1) if alternate else (20, 27, 39, 2.1)
    else:
        a, b, c, disp = (31, 42, 57, 0.64) if alternate else (40, 49, 70, 0.64)
    d = np.arange(f.shape[-1]) - f.shape[-1] // 2
    t = abs(d)
    side = (t >= b) & (t <= c)
    l = np.median(f[side & (d < 0)])
    r = np.median(f[side & (d > 0)])
    continuum = (l + r) / 2 + (r - l) * d / (b + c)
    if min(l, r) <= 0:
        return np.nan
    return disp * np.sum((f / continuum - 1)[t <= a])


def values(tab, spec):
    rows = []
    for p in tab.itertuples():
        y = spec[p.key]
        ir = p.band == "NS"
        vals = [ew(z, ir) for z in y]
        rows.append([*vals, ew(y[0], ir, True)])
    return tab.assign(**dict(zip(["ew", "narrow", "wide", "alt"], np.array(rows).T)))


def asas():
    C.mkdir(exist_ok=True, parents=True)
    p = C / "asas.txt"
    if not p.exists():
        r = requests.get(
            "https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?180204-2337.7,asas3", timeout=75
        )
        r.raise_for_status()
        assert b"180204-2337.7" in r.content
        p.write_bytes(r.content)
    rows = []
    for l in p.read_text().splitlines():
        if l.startswith("#desig="):
            valid = l.split("=")[-1].strip() == "180204-2337.7"
        if not l.strip() or l.startswith("#"):
            continue
        a = l.split()
        if a[11] == "A" and 0 < float(a[1]) < 25:
            rows.append([float(a[i]) for i in [0, 1, 2, 6, 7]] + [int(valid)])
    return pd.DataFrame(rows, columns=["hjd", "v", "v1", "err", "err1", "exact"])


def dates(tab):
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    site = EarthLocation.from_geodetic(-155.478, 19.826, 4150)
    target = SkyCoord(270.51718, -23.62838, unit="deg")
    ut = (
        pd.to_datetime(tab.night.astype(str), format="%Y%m%d")
        + pd.to_timedelta(tab.ut)
        + pd.to_timedelta(tab.exp / 2, unit="s")
    )
    instant = Time(ut.to_numpy(), scale="utc", location=site)
    return (instant + instant.light_travel_time(target, kind="heliocentric")).utc.jd - 2450000


def spatial(p, row):
    z = fits.getdata(p, do_not_scale_image_data=True).astype(float)
    x, y = int(row.xc), int(row.yc)
    # Median along dispersion in narrow strips to suppress cosmic rays.
    u = np.arange(-75, 76)
    r = np.arange(-32, 33)
    cut = z[y + r[:, None], x + u]
    cut -= np.median(cut[abs(r) > 18], axis=0)
    return np.array(
        [
            np.median(cut[:, (u >= lo) & (u <= hi)], axis=1)
            for lo, hi in [(-70, -49), (-12, 12), (49, 70), (-7, 7), (-43, -30), (30, 43)]
        ]
    )


def displacement(profiles, radius=10, core=1):
    cont = (profiles[:, 0] + profiles[:, 2]) / 2
    line = profiles[:, core] - cont
    r = np.arange(-32, 33)
    mask = abs(r) <= radius

    def centroid(y):
        return (y[:, mask] @ r[mask]) / y[:, mask].sum(1)

    return centroid(cont) - centroid(line)
