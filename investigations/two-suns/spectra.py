"""Optional raw red HIRES check. Only differences within an extraction matter."""

import json, csv
from pathlib import Path
import requests
import numpy as np
from astropy.io import fits
from obtain import CACHE

KECK = CACHE / "hires"
HOST = "https://koa.ipac.caltech.edu/"


def cache(name, url, params):
    KECK.mkdir(exist_ok=True, parents=True)
    dest = KECK / name
    if not dest.exists():
        for _ in range(3):
            try:
                r = requests.get(HOST + url, params=params, timeout=40)
                r.raise_for_status()
                if name.endswith(".gz"):
                    assert r.content[:2] == b"\x1f\x8b", r.content[:135]
                if name.endswith(".json"):
                    assert "result" in r.json(), r.text[:140]
                dest.write_bytes(r.content)
                break
            except Exception as e:
                exc = e
        else:
            raise exc
    return dest


def rows(n):
    a, b = {34: (296.435823, 44.641559), 35: (294.496969, 46.689709)}[n]
    p = cache(
        f"{n}.csv",
        "TAP/sync",
        dict(
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            QUERY=f"SELECT koaid,object,ra,dec,utdatetime,mjd,elaptime,semid,deckname,filehand,waveblue,wavered FROM koa_hires WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a},{b},0.01)) and koaimtyp='object'",
        ),
    )
    return [
        r for r in csv.DictReader(p.read_text().splitlines()) if float(r["mjd"]) < 61300
    ]


def folders(r):
    k = r["koaid"]
    p = cache(
        k + ".json",
        "cgi-bin/KoaAPI/nph-getL1list",
        dict(instrument="HIRES", koaid=k, filehand=r["filehand"]),
    )
    return json.loads(p.read_bytes())["result"]


def redorders(r):
    d = folders(r)
    out = []
    for f in d.get("data", []):
        if f["subdir"] == "binaryfits/ccd3/flux":
            for name in sorted(f["lev1files"]):
                out.append(
                    (
                        name,
                        r["koaid"],
                        d["lev1subdir_prefix"] + "/" + f["subdir"] + "/" + name,
                    )
                )
    return out


def red(arg):
    name, k, path = arg
    return cache(
        name,
        "cgi-bin/KoaAPI/nph-dnloadL1data",
        dict(instrument="HIRES", koaid=k, filehand=path),
    )


def raw(r):
    p = cache(
        r["koaid"],
        "cgi-bin/getKOA/nph-getKOA",
        dict(return_mode="json", filehand=r["filehand"]),
    )
    if not p.open("rb").read(7) == b"SIMPLE ":
        raise ValueError("Not a raw spectrum: " + p.name)
    return p


def template(name):
    base = "https://phoenix.astro.physik.uni-goettingen.de/data/HiResFITS/"
    ver = "PHOENIX-ACES-AGSS-COND-2011"
    f = (
        "WAVE_" + ver + ".fits"
        if name == "wave"
        else ver + "/Z-0.0/lte0" + str(name) + "-4.50-0.0." + ver + "-HiRes.fits"
    )
    x = KECK / Path(f).name
    if not x.exists():
        r = requests.get(base + f, timeout=(12, 100))
        r.raise_for_status()
        assert r.content.startswith(b"SIMPLE ")
        x.write_bytes(r.content)
    return fits.getdata(x)


def sky():
    p = KECK / "sky.fits"
    if not p.exists():
        root = "https://etimecalret-002.eso.org/observing/etc"
        inputs = dict(
            airmass=1.25,
            pwv_mode="pwv",
            season=0,
            time=0,
            pwv=2.5,
            msolflux=130.0,
            incl_moon="N",
            moon_sun_sep=90.0,
            moon_target_sep=45.0,
            moon_alt=45.0,
            moon_earth_dist=1.0,
            incl_starlight="N",
            incl_zodiacal="N",
            ecl_lon=135.0,
            ecl_lat=90.0,
            incl_loweratm="Y",
            incl_upperatm="Y",
            incl_airglow="Y",
            incl_therm="N",
            therm_t1=0.0,
            therm_e1=0.0,
            therm_t2=0.0,
            therm_e2=0.0,
            therm_t3=0.0,
            therm_e3=0.0,
            vacair="vac",
            wmin=645.0,
            wmax=805.0,
            wgrid_mode="fixed_wavelength_step",
            wdelta=0.001,
            wres=20000,
            wgrid_user=[500.0, 510.0, 520.0, 530.0, 540.0, 550.0],
            lsf_type="none",
            lsf_gauss_fwhm=5.0,
            lsf_boxcar_fwhm=5.0,
            observatory="paranal",
            temp_flag=0,
        )
        r = requests.post(
            root + "/bin/script/skycalc_api.py", data=json.dumps(inputs), timeout=140
        )
        r.raise_for_status()
        res = r.json()
        assert res["status"] == "success", str(res)[:280]
        z = requests.get(root + "/tmp/" + res["tmpdir"] + "/skytable.fits", timeout=110)
        z.raise_for_status()
        assert z.content.startswith(b"SIMPLE")
        p.write_bytes(z.content)
    return fits.getdata(p)


from scipy.ndimage import gaussian_filter1d, median_filter
from functools import lru_cache

LIGHT = 299792.458


def trace(image, order):
    # Fit smooth order centers to the star itself. Use the dispersion and
    # spatial coordinates in the raw red CCD, binned three in space.
    center = [649, 595, 537, 478, 417, 353, 285, 215, 142, 65][order]
    j = np.arange(4096)
    u = (j - 2048) / 2048
    y = center - (26 + order * 0.6) * u - 7 * u * u
    k = np.arange(-21, 22)
    a = image[j[:, None], np.rint(y[:, None]).astype(int) + k]
    # Median over 64 dispersion pixels rejects isolated cosmic rays.
    med = np.nanmedian(a.reshape(64, 64, -1), axis=1)
    v = u.reshape(64, 64).mean(1)
    sm = gaussian_filter1d(med, 1.1, axis=1)
    d = k[np.nanargmax(sm, axis=1)]
    for i in range(4):
        w = abs(k[None, :] - d[:, None]) <= 4
        z = w * np.maximum(0.0, med - np.nanmedian(med, axis=1)[:, None])
        center = (z @ k) / np.maximum(0.1, z.sum(1))
        take = (abs(center - d) < (4.0 if i == 0 else 1.5)) & (z.sum(1) > 1.0)
        cf = np.polyfit(v[take], center[take], 3)
        d = np.polyval(cf, v)
    return y + np.polyval(cf, u)


def extract(r):
    p = raw(r)
    h = fits.getheader(p)
    assert h["BINNING"] == "3,1"
    img = fits.getdata(p, ext=3).astype(float)
    xs = np.arange(4096)
    flux = []
    for i in range(10):
        y = trace(img, i)
        off = np.arange(-12, 13)
        yi = np.rint(y[:, None]).astype(int) + off
        a = img[xs[:, None], yi]
        sky = np.nanmedian(a[:, abs(off) >= 8], axis=1)
        w = np.exp(-0.5 * ((yi - y[:, None]) / 1.85) ** 2)
        f = np.sum((a - sky[:, None]) * w, axis=1)
        flux.append(f)
    return np.array(flux)


@lru_cache(None)
def refwave():
    # Initial dispersion only. The common reference's heliocentric velocity
    # is removed and the narrow terrestrial spectrum sets the relative scale.
    r = next(r for r in rows(35) if r["koaid"] == "HI.20110902.34737.fits")
    wave = []
    for o in redorders(r):
        p = red(o)
        h = fits.getheader(p)
        y = fits.getdata(p)
        wave.append(y["wave"] / (1 + h["HELIOVEL"] / LIGHT))
    return np.array(wave)


@lru_cache(None)
def tell():
    d = sky()
    return d["lam"] * 10, gaussian_filter1d(d["trans"], 6.0)


def highpass(x):
    good = np.isfinite(x)
    z = np.arange(len(x))
    y = np.interp(z, z[good], x[good])
    b = median_filter(y, 41)
    c = gaussian_filter1d(b, 60)
    u = (y - c) / np.maximum(c, np.maximum(1.0, 0.25 * np.median(c)))
    return np.clip(u - gaussian_filter1d(np.clip(u, -1.0, 1.0), 22), -1.1, 0.5)


def clean(r):
    p = KECK / (r["koaid"] + ".npy")
    if not p.exists():
        np.save(p, extract(r))
    return np.array([highpass(z) for z in np.load(p)])


from orbits import state, STAR
from scipy.optimize import least_squares
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False


def expected(n, r):
    a, b = {34: (296.435823, 44.641559), 35: (294.496969, 46.689709)}[n]
    loc = EarthLocation.from_geodetic(-155.4783 * u.deg, 19.826 * u.deg, 4160 * u.m)
    t = Time(
        float(r["mjd"]) + float(r["elaptime"]) / 172800,
        format="mjd",
        scale="utc",
        location=loc,
    )
    targ = SkyCoord(a, b, unit="deg")
    v = targ.radial_velocity_correction(obstime=t).to_value("km/s")
    dt = t.tdb.jd + t.light_travel_time(targ).to_value("day") - 2450000 - STAR[n].start
    m = STAR[n].m
    dv = state(STAR[n].binary, sum(m), dt)[5] * 149597870.7 / 86400.0
    return v, (3.7 if n == 34 else 21.9) + dv * np.array([m[1], -m[0]]) / sum(m)


@lru_cache(None)
def models(temp, width=3.5):
    wave = template("wave")
    ok = (wave > 6500) & (wave < 8050)
    wave = wave[ok]
    y = template(temp)[ok].astype(float)
    smooth = gaussian_filter1d(y, width * 7250 / LIGHT / np.median(np.diff(wave)))
    cont = gaussian_filter1d(smooth, 70)
    flux = smooth / cont - 1
    return wave, flux


@lru_cache(None)
def air():
    x, y = tell()
    return x, y - gaussian_filter1d(y, 70)


def dispersion(f, deg=1):
    # O2 bands lie preferentially at the high-pixel end of their orders.
    # Water lines and the O2 bands jointly measure changes in dispersion.
    orders = [2, 3, 4, 5, 7, 8, 9]
    wave = refwave()[orders, 90:-90]
    Y = f[orders, 90:-130]
    sw, st = air()
    take = np.zeros_like(Y, bool)
    for shift in range(-6, 11, 2):
        take |= np.abs(np.interp(wave * (1 + shift / LIGHT), sw, st)) > 0.019
    o, i = np.where(take)
    x = wave[o, i]
    y = Y[o, i]
    u = (i + 90 - 2028.0) / 2028.0
    v = (np.array(orders)[o] - 4.5) / 4.5

    def model(p):
        d = p[0] + p[1] * u + p[2] * v
        if deg > 1:
            d = d + p[3] * u * v + p[4] * u * u
        return p[-len(orders) :][o] * np.interp(x * (1 + d / LIGHT), sw, st)

    sol = least_squares(
        lambda p: model(p) - y,
        np.r_[3.0, np.zeros(2 if deg <= 1 else 4), np.ones(len(orders))],
        loss="soft_l1",
        f_scale=0.11,
    )
    if not sol.success:
        raise ValueError(sol.message)
    if deg == 0:
        offsets = []
        for j in (2, 7):
            w = refwave()[j, 110:-110]

            def res(p):
                return p[1] * np.interp(w * (1 + p[0] / LIGHT), sw, st) - f[j, 110:-150]

            s = least_squares(
                res, [2.0, 0.7], bounds=([-10, 0], [15, 3]), loss="soft_l1", f_scale=0.1
            )
            if not s.success:
                raise ValueError(s.message)
            offsets.append(s.x[0])
        return np.r_[np.mean(offsets), 0.0, 0.0]
    return sol.x[: -len(orders)]


def measure(n, r, orders=range(10), width=3.5, deg=1):
    f = clean(r)
    sw, st = tell()
    b, init = expected(n, r)
    t1, t2 = (5600, 5200) if n == 35 else (5900, 5900)
    wave, ma = models(t1, width)
    _, mb = models(t2, width)
    p = dispersion(f, deg)
    vals = []
    for j in orders:
        scatter = np.median(abs(f[j, 110:-150])) / 0.67449
        u = (np.arange(4056)[110:-110] - 2028.0) / 2028.0
        v = (j - 4.5) / 4.5
        shift = p[0] + p[1] * u + p[2] * v
        if deg > 1:
            shift += p[3] * u * v + p[4] * u * u
        x = refwave()[j, 110:-110] * (1 + shift / LIGHT)
        y = f[j, 110:-150]
        take = (
            (np.interp(x, sw, st) > np.max(np.interp(x, sw, st)) - 0.025)
            & (abs(x - 6564.6) > 13)
            & (np.abs(y) < 0.6)
        )
        assert take.sum() > 300
        x = x[take]
        y = y[take]

        def flux(p):
            return p[2] * np.interp(x * (1 + (b - p[0]) / LIGHT), wave, ma) + p[
                3
            ] * np.interp(x * (1 + (b - p[1]) / LIGHT), wave, mb)

        def res(p):
            return flux(p) - y

        sol = least_squares(
            res,
            [*init, 0.6, 0.4],
            bounds=([*(init - 15), 0.01, 0.01], [*(init + 15), 1.4, 1.4]),
            loss="soft_l1",
            f_scale=1.7 * scatter,
        )
        if not sol.success:
            raise ValueError(sol.message)
        er = np.sqrt(np.diag(np.linalg.pinv(sol.jac.T @ sol.jac))) * scatter
        vals.append([*sol.x, *er[:2], np.average(sol.x[:2], weights=STAR[n].m)])
    return p, np.asarray(vals)


def rerun(n):
    data = []
    rr = sorted(rows(n), key=lambda r: float(r["mjd"]))
    assert len(rr) == {34: 7, 35: 9}[n]
    for r in rr:
        alt = []
        for deg, w in [(1, 3.5), (2, 3.5), (1, 4.5), (0, 3.5)]:
            a, b = measure(n, r, deg=deg, width=w)
            g = np.array(STAR[n].m) / sum(STAR[n].m)
            e = np.maximum(0.03, np.linalg.norm(b[:, 4:6] * g, axis=1))
            alt.append(
                np.r_[
                    expected(n, r)[1],
                    np.average(b[:, 6], weights=1 / e**2),
                    1 / np.sqrt(np.sum(e**-2)),
                    np.average(b[:, :2], axis=0, weights=1 / e**2),
                    b[:, 6],
                    a[:3],
                ]
            )
        data.append(alt)
    return np.array(data), np.array([r["koaid"] for r in rr])
