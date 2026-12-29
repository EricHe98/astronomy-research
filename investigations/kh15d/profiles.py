"""Re-extract stellar velocity profiles. All velocities in km/s, optical air wavelengths in Å."""

from functools import lru_cache

import astropy.units as au
import numpy as np
import pandas as pd
from archive import C, digest, inventory
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d as gf
from scipy.ndimage import median_filter
from scipy.signal import find_peaks

V = np.arange(-250.0, 251.0, 2.0)
kh = (100.293077, 9.475951)


def group(name):
    return [r for r in inventory()["files"] if r["group"] == name]


def kday(d):
    a = pd.DataFrame(group("old") + group("new")).rename(columns={"file": "koaid"})
    return a[a.koaid.str.contains(d)].assign(koaimtyp="object")


iers.conf.auto_download = False
c = 299792.458


def vac2air(x):
    s = (10000 / x) ** 2
    return x / (1 + 1.0e-8 * (8342.13 + 2406030 / (130 - s) + 15997 / (38.9 - s)))


def bc(jd):
    return (
        SkyCoord(*kh, unit="deg")
        .radial_velocity_correction(
            "barycentric",
            obstime=Time(jd, format="jd"),
            location=EarthLocation.from_geodetic(-70.403, -24.6254, 2648),
        )
        .to_value(au.km / au.s)
    )


def read(p):
    a = fits.getdata(p)
    h = fits.getheader(p)
    v = 0.0 if h["SPECSYS"] == "HELIOCEN" else bc(h["MJD-OBS"] + 2400000.5 + h["EXPTIME"] / 172800)
    return [
        a[0][k].astype(float)
        * (
            (10 if fits.getheader(p, 1)["TUNIT1"] == "nm" else 1) * (1 + v / c)
            if k == "WAVE"
            else 1
        )
        for k in ["WAVE", "FLUX_REDUCED", "ERR_REDUCED"]
    ]


@lru_cache(None)
def model(t=4500, s=8):
    x = fits.getdata(C / "phoenixwave.fits")
    m = (x > 4550) & (x < 8800)
    y = fits.getdata(C / f"phoenix{t}.fits")[m].astype(float)
    x = vac2air(x[m])
    sig = s / c / np.median(np.diff(np.log(x)))
    a = gf(y, sig)
    return x, a / gf(a, 150) - 1


vgrid = np.arange(-200, 201.0)


def profile(w, y, ref, shifts=V, velocity=False):
    # Positive-lag correlation means the absorption is redder than the template.
    w, t = np.asarray(w), np.asarray(y)
    if velocity:
        xx, yy = ref
    else:
        xx, yy = c * np.log(ref[0]), ref[1]
        w = c * np.log(w)
    a = np.array([np.interp(w - v, xx, yy) for v in shifts])
    a -= a.mean(axis=1)[:, None]
    return (a @ (t - t.mean())) / np.maximum(np.linalg.norm(a, axis=1), 1.0e-12)


def clean(w):
    ok = np.ones(len(w), bool)
    for a, b in [
        (4840, 4880),
        (5567, 5587),
        (5765, 5840),
        (5870, 5910),
        (6260, 6330),
        (6357, 6373),
        (6525, 6600),
        (6673, 6681),
        (6704, 6711),
        (6713, 6736),
        (6850, 6965),
        (7150, 7350),
        (7580, 7695),
    ]:
        ok &= (w < a) | (w > b)
    return ok


def esocc(r, t=4500):
    p = C / r["file"]
    feros = r["group"] == "feros"
    if feros:
        d = fits.getdata(p)[0]
        w, y = d["WAVE"].astype(float), d["FLUX"].astype(float)
        e = np.ones_like(w)
    else:
        w, y, e = read(p)
    ok = np.isfinite(w + y + e) & (e > 0) & (w > 4800) & (w < 6815)
    w = w[ok]
    y = y[ok]
    e = e[ok]
    b = median_filter(y, 201)
    noise = np.median(e) if not feros else np.median(abs(y - b)) * 1.48
    good = (abs(y - b) < np.maximum(5 * noise, 0.9 * abs(b))) & clean(w)
    if not feros:
        good &= b > 3
    z = (y - b) / (np.maximum(e, 0.65 * noise) if not feros else noise)
    out = []
    for a in np.arange(4800, 6815, 80):
        m = (w >= a) & (w < a + 80) & good
        if m.sum() < 420:
            continue
        out.append(profile(w[m], z[m], model(t, 5)))
    return np.array(out)


def frame(f):
    with fits.open(C / f, do_not_scale_image_data=True) as h:
        z = h[0].data.astype(float) + 32768
    return z[:, :2048]


def old(d):
    return kday(d).query("koaimtyp=='object' and targname=='HD36003'").iloc[0].koaid


def trace(d):
    a = frame(old(d))
    x = np.arange(a.shape[1])

    def pk(t):
        return find_peaks(np.median(a[:, t - 25 : t + 25], axis=1), prominence=130, distance=17)[0]

    centers = pk(1024)
    centers = centers[(centers > 24) & (centers < 991)]
    y = []
    for i in centers:
        q = []
        v = []
        for t in range(55, 2020, 65):
            guess = int(i + 0.015 * (t - 1024))
            js = np.arange(guess - 10, guess + 11)
            js = js[(js > 0) & (js < 1024)]
            col = np.median(a[js, t - 24 : t + 24], axis=1)
            m = js[col.argmax()]
            sel = abs(js - m) <= 4
            if col.max() < 1100:
                continue
            q.append(t)
            v.append(np.average(js[sel], weights=np.maximum(col[sel] - np.median(col), 0)))
        p = np.polynomial.Polynomial.fit(q, v, 3)
        y.append(p(x))
    return np.array(y)


def koabc(r):
    t = (
        Time(r.koaid[3:7] + "-" + r.koaid[7:9] + "-" + r.koaid[9:11]).jd
        + (float(r.koaid.split(".")[2]) + r.exptime / 2) / 86400
    )
    return (
        SkyCoord(float(r.ra), float(r.dec), unit="deg")
        .radial_velocity_correction(
            "barycentric",
            obstime=Time(t, format="jd"),
            location=EarthLocation.from_geodetic(-155.4783, 19.8283, 4160),
        )
        .to_value(au.km / au.s)
    )


def optimal(f, tr, off, offsets=(0,)):
    a = frame(f)
    y = tr + off
    x = np.arange(y.shape[1])
    dx = np.arange(-8, 9)
    delta = np.rint(y) - y
    arr = a[(np.rint(y).astype(int)[:, :, None] + dx).clip(0, 1023), x[:, None]]
    sky = np.median(arr[:, :, (abs(dx) >= 5) & (abs(dx) <= 7)], axis=-1)

    def extract(shift):
        wt = np.exp(-0.5 * ((dx + delta[:, :, None] - shift) / 1.35) ** 2)
        # A fixed background at ±5–7 would use the off-axis test pixels
        # to subtract themselves. Keep the original centered extraction.
        bg = sky
        if shift != 0:
            ref = (dx * np.sign(shift) <= -5) & (abs(dx) <= 7)
            bg = np.median(arr[:, :, ref], axis=-1)
            wt = np.where(ref, 0.0, wt)
        return ((arr - bg[:, :, None]) * wt).sum(-1) / np.sum(wt**2, axis=-1)

    return np.stack([extract(u) for u in offsets])


def broad(f):
    return gf(f, 22, axis=-1)


def oldcc(d):
    df = kday(d)
    row = df[df.targname.eq("HD36003")].iloc[0]
    tr = trace(d)
    s = optimal(row.koaid, tr, 0)[0]
    temp = np.clip((s - broad(s)) / np.maximum(broad(s), 3000), -0.5, 0.25)
    q = df[df.targname.eq("KH 15D") & (df.exptime > 1000)].sort_values("koaid")
    b = koabc(q.iloc[len(q) // 2]) - koabc(row) - 55.48
    # Fixed nightly spatial shifts in pixels from the KH 15D continuum ridge
    # relative to the HD 36003 trace. No spectral velocities used.
    off = -0.56 if d.endswith("10") else 0.63
    # For displaced tests use only the opposite side of the slit for sky.
    spatial = np.stack([optimal(f, tr, off, range(-6, 7, 2)) for f in q.koaid], axis=1)
    a = spatial[3]

    def stack(a):
        m = np.median(a, axis=0)
        scale = np.sqrt(0.7 * np.maximum(m, 1) + 10)
        z = np.where(abs(a - m) < 5 * scale, a, m)
        x = z.mean(axis=0)
        return np.clip(x - broad(np.clip(x, -20, 25)), -6, 5)

    # log-wavelength distortion from HD 36003 vs PHOENIX, not a target fit.
    pix = np.arange(2048) - 1024
    base = 2.14 * pix - 0.000073 * pix**2
    xx, t = model(4500, 3.6)
    chunks = []
    for i in range(len(s)):
        n = (74 if d.endswith("10") else 73) - i
        cen = c * np.log(355690 / n)
        bounds = []
        for a0 in range(60, 1860, 170):
            m = slice(a0, a0 + 170)
            shifts = np.arange(-75, 76)
            fit = profile(cen + base[m], temp[i, m], (c * np.log(xx), t), shifts, True)
            strength = fit.max() / np.linalg.norm(temp[i, m] - temp[i, m].mean())
            if strength > 0.55:
                bounds.append([pix[a0 + 85], -shifts[fit.argmax()]])
        chunks.extend([[i, x0, offset] for x0, offset in bounds])

    # A single smooth curvature + order trend fit to all well-correlated chunks.
    def design(i, x):
        i = np.broadcast_to(i, x.shape)
        return np.column_stack([np.ones(len(i)), i, i * i, x, x * x, x**3, x * i])

    i, x, z = np.array(chunks).T
    X = design(i, x)
    sel = abs(z - (17 - i)) < 16
    for _ in range(4):
        coefs = np.linalg.lstsq(X[sel], z[sel], rcond=None)[0]
        sel = abs(z - X @ coefs) < 3.5
    assert sel.sum() > 125
    print(
        d,
        "calibration chunks and RMS",
        sel.sum(),
        round(np.std((z - X @ coefs)[sel]), 2),
        flush=True,
    )

    def get(data, synthetic=False):
        out = []
        for i in range(len(s)):
            cen = c * np.log(355690 / ((74 if d.endswith("10") else 73) - i))
            axis = base + design(i, pix) @ coefs + cen
            ok = (abs(pix) < 886) & clean(np.exp((axis + b) / c))
            # Axis for HD 36003 is its rest frame. The differential correction b
            # converts it to the heliocentric frame for KH 15D.
            ref = (c * np.log(xx), t) if synthetic else (axis, temp[i])
            out.append(profile(axis[ok] + b, data[i, ok], ref, V, True))
        return np.array(out)

    parts = np.array_split(a, 2)
    # In the order containing Li I, also retain observed sky-subtracted profiles before CCF masking.
    i = 21 if d.endswith("10") else 20
    wave = np.exp((base + design(i, pix) @ coefs + c * np.log(355690 / 53) + b) / c)
    strips = np.stack([strip(wave, q[i]) for q in a])
    # Same reference and masks at every offset. Save order means in the
    # unstandardized scale to retain the spatial contrast of the light.
    slit = np.stack([get(stack(row)).mean(0) for row in spatial])
    return (
        [get(stack(a)), get(stack(a), True), get(stack(parts[0])), get(stack(parts[1]))],
        strips,
        slit,
    )


def fresh(yr, raw):
    z = fits.getdata(raw, 3, do_not_scale_image_data=True).astype(float) + 32768
    ff = sorted(C / r["file"] for r in group("wave") if r["file"].startswith("koaHI." + str(yr)))
    for p in ff:
        j = int(p.name.split("_")[-2])
        a = fits.getdata(p)
        q = np.arange(4056)
        v = a["raw_col"]
        dx = np.arange(-24, 25)
        y = z[q[:, None], np.clip(np.rint(v[:, None] + dx).astype(int), 4, 686)]
        y = y - np.median(y, axis=1)[:, None]
        rr = np.mean(np.clip(y, -5, 8 if yr == 2013 else 70), axis=0)
        it = rr.argmax()
        if abs(dx[it]) >= 21:
            print("skip", j)
            continue
        # get weighted position over 10 segments
        r = np.arange(220, 3900, 400)
        cen = []
        for k in r:
            prof = np.mean(np.clip(y[k - 200 : k + 200], -6, 12 if yr == 2013 else 300), axis=0)
            ok = abs(dx - dx[it]) < 5
            cen.append(
                np.average(dx[ok], weights=np.maximum(prof[ok] - np.median(prof), 0) + 1.0e-6)
            )
        off = np.polyval(np.polyfit(r, cen, 2), q)
        spatial = dx - off[:, None]
        weight = np.exp(-0.5 * (spatial / 1.25) ** 2)
        noise = (abs(spatial) > 5) & (abs(spatial) < 10)
        sky = np.sum(np.clip(y, -12, 30) * noise, axis=1) / noise.sum(1)
        flux = np.sum((y - sky[:, None]) * weight, axis=1) / np.sum(weight * weight, axis=1)
        h = fits.getheader(p)
        w = vac2air(a["wave"].astype(float))
        if yr == 2013:
            corr = koabc(kday("20130127").query("targname=='kh15d'").iloc[0]) - h["HELIOVEL"]
            w = w * (1 + corr / c)
        yield j, w, flux, rr.max(), off[2000]


def moderncc(yr):
    r = next(
        r
        for r in group("new")
        if r["file"].startswith("HI." + str(yr)) and r["targname"].lower() == "kh15d"
    )
    cc = []
    traces = []
    for j, w, f, contrast, off in fresh(yr, C / r["file"]):
        b = median_filter(f, 121)
        sig = np.sqrt(3 + np.clip(b, 0, 1000) * 0.45)
        y = np.clip((f - b) / sig, -4, 4)
        ok = (w > 6580) & (w < 7800) & clean(w)
        if ok.sum() < 470:
            continue
        traces.append([j, contrast, np.median(f)])
        cc.append(profile(w[ok], y[ok], model(4500, 6)))
    return np.stack(cc), np.array(traces)


def gaia_rvs():
    r = pd.read_csv(C / "EPOCH_PARAMETERS_RVS_SINGLE.csv")
    p = pd.read_csv(C / "EPOCH_PHOTOMETRY.csv")
    s = pd.read_csv(C / "EPOCH_SPECTRUM_RVS.csv")
    table = (
        r.merge(p, on="transit_id", validate="1:1")
        .merge(s, on="transit_id", validate="1:1")
        .sort_values("obs_time_rv_x")
    )
    assert len(table) == 13 and not table.rv_validity_flag.any() and not table.is_contaminated.any()
    assert np.allclose(table.obs_time_rv_x, table.obs_time_rv_y)
    w = vac2air(8460.0 + np.arange(961) * 0.25)

    def parse(a):
        return np.fromstring(a[1:-1], sep=",")

    out = []
    for r in table.itertuples():
        y = parse(r.flux)
        e = parse(r.flux_error)
        use = np.isfinite(y + e) & (e > 0)
        y = np.where(use, y, 1.0)
        sig = np.where(use, np.maximum(e, np.nanmedian(e[use]) * 0.75), np.inf)
        # Gaia RVS epoch wavelengths are vacuum, barycentric (not stellar rest).
        out.append(profile(w, np.clip((y - gf(y, 32)) / sig, -5, 5), model(4500, 12)))
    return np.array(out), np.array([table.obs_time_rv_x, table.g_mag, table.rv_invalid_reason]).T


def fiber():
    rows = []
    for a, b in list(zip(group("gf"), group("check"), strict=True)) + [
        (r, None) for r in group("center")
    ]:
        assert b is None or abs(a["jd"] - b["jd"]) < 0.002
        row = [a["jd"]]
        for r in [a, b]:
            if r is None:
                row.extend([0.0, 0.0, 0.0])
                continue
            p = C / r["file"]
            x, y, e = read(p)
            m = (x > 6446) & (x < 6816) & np.isfinite(y + e) & (e > 0)
            x, y, e = x[m], y[m], e[m]
            b0 = median_filter(y, int(6 / np.median(np.diff(x))) | 1)
            noise = np.median(e)
            sig = np.maximum(e, noise * 0.8)
            ok = (
                (abs(y - b0) < np.maximum(6 * noise, 0.8 * abs(b0)))
                & ((x < 6536) | (x > 6595))
                & ((x < 6704) | (x > 6711))
                & ((x < 6714) | (x > 6735))
                & ((x < 6674) | (x > 6679))
            )
            z = profile(x[ok], ((y - b0) / sig)[ok], model(4500, 9), vgrid)
            j = z.argmax()
            row.extend(
                [vgrid[j], z[j], (z[j] - np.median(z)) / np.std(z[abs(vgrid - vgrid[j]) > 35])]
            )
        rows.append(row)
    return np.array(rows)


def zero():
    # Differential O2 offset, checked on HD 36003. Shift back to the observer's frame.
    obs = {}
    ref = []
    for yr in [2012, 2013, 2014, 2020]:
        r = next(
            r
            for r in group("new")
            if r["file"].startswith("HI." + str(yr))
            and (r["targname"].lower() == "kh15d" if yr != 2013 else r["targname"] == "36003")
        )
        for j, w, f, _, _ in fresh(yr, C / r["file"]):
            if yr == 2013:
                w /= (
                    1
                    + (
                        koabc(kday("20130127").query("targname=='kh15d'").iloc[0])
                        - koabc(kday("20130127").query("targname=='36003'").iloc[0])
                    )
                    / c
                )
                ok = clean(w) & (w < 7800)
                if ok.sum() > 470:
                    cc = profile(
                        w[ok],
                        np.clip(f / np.maximum(median_filter(f, 101), 5) - 1, -0.65, 0.35)[ok],
                        model(4500, 5),
                        vgrid,
                    )
                    ref.append(vgrid[cc.argmax()])
            if j == 8:
                vhel = fits.getheader(
                    next(
                        C / r["file"]
                        for r in group("wave")
                        if r["file"].startswith(f"koaHI.{yr}") and "_3_08_" in r["file"]
                    )
                )["HELIOVEL"]
                obs[yr] = w / (1 + vhel / c), np.clip(f / np.maximum(gf(f, 121), 1), 0, 2)
    offsets = []
    shifts = np.arange(-14, 14, 0.05)
    for yr, (w, f) in obs.items():
        ok = (w > 7592) & (w < 7638)
        cc = profile(w[ok], f[ok], obs[2013], shifts)
        offsets.append([yr, shifts[cc.argmax()], cc.max() / np.linalg.norm(f[ok] - f[ok].mean())])
    return np.array(offsets), np.array(ref)


# A narrow strip centered on Li I plus control windows. A stack carries no
# absolute flux calibration, so treat line depths as local relative contrasts.
def strip(w, y):
    out = np.arange(6679.0, 6715.001, 0.05)
    return np.interp(out, w, y)


def ec_strip(r):
    w, y, e = read(C / r["file"])
    return strip(w, y)


def produce():
    for r in inventory()["files"]:
        if digest(C / r["file"]) != r["sha"]:
            raise RuntimeError(r["file"])
    z = {}
    for r in group("uv") + group("feros"):
        i = str(r["idx"])
        z[r["group"] + i] = esocc(r)
        if i in ["1", "2"]:
            z[i + "alt"] = esocc(r, 4000)
    z["liUVES"] = np.stack([ec_strip(r) for r in group("uv") if r["idx"] in [1, 2]])
    for d in ["10", "12"]:
        ccs, z["liMar" + d], z["slit" + d] = oldcc("200403" + d)
        z[d] = np.array(ccs)
    for year in [2012, 2013, 2014, 2020]:
        z[str(year)], z["tr" + str(year)] = moderncc(year)
    z["rvs"], z["gaia"] = gaia_rvs()
    z["fiber"] = fiber()
    z["oxygen"], z["standard"] = zero()
    return {k: np.round(v, 5) for k, v in z.items()}


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--save", action="store_true")
    args = parser.parse_args()
    z = produce()
    if args.save:
        np.savez_compressed("velocities.npz", **z)
    else:
        with np.load("velocities.npz") as a:
            assert set(a.files) == set(z)
            for k, v in z.items():
                np.testing.assert_allclose(v, a[k], rtol=1e-5, atol=3e-5, err_msg=k)
        print("Raw reconstruction passed")
