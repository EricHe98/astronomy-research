"""Later TESS visits. The same sky position is used for all extractions."""

import io
import zipfile

import numpy as np

from obtain import retrieve

RA, DEC = 102.01955, -44.31620


def cut(sector):
    from astropy.io import fits

    p = retrieve(
        f"ffi{sector}.zip",
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        {"ra": RA, "dec": DEC, "sector": sector, "x": 15, "y": 15, "units": "px"},
        b"PK",
    )
    with zipfile.ZipFile(p) as z:
        (name,) = [k for k in z.namelist() if k.endswith(".fits")]
        return fits.open(io.BytesIO(z.read(name)), memmap=False)


def position_time(h):
    from astropy import units as u
    from astropy.constants import c
    from astropy.coordinates import SkyCoord, get_body_barycentric
    from astropy.time import Time
    from astropy.wcs import WCS

    x, y = WCS(h[2].header).all_world2pix(RA, DEC, 0)
    d = h[1].data
    t = d["TIME"].astype(float)
    tb = t - d["TIMECORR"]
    good = np.isfinite(tb)
    unit = SkyCoord(RA * u.deg, DEC * u.deg).cartesian.xyz.value
    grid = np.linspace(min(tb[good]) - 0.1, max(tb[good]) + 0.1, 350)
    xyz = get_body_barycentric(
        "earth", Time(grid + 2457000, format="jd", scale="tdb")
    ).xyz
    delay = (unit @ xyz / c).to_value(u.day)
    return float(x), float(y), tb + np.interp(tb, grid, delay)


def image_curve(h, ap=3.2):
    d = h[1].data
    meta = h[1].header
    assert meta["TIMESYS"] == "TDB" and meta["BJDREFI"] == 2457000
    x, y, t = position_time(h)
    v, u = np.indices(d["FLUX"].shape[1:])
    r = np.hypot(u - x, v - y)
    g = (d["QUALITY"] == 0) & np.isfinite(t)
    img = d["FLUX"][g].astype(float)
    sky = np.nanmedian(img[:, r >= 5.5], axis=1)
    sub = img - sky[:, None, None]
    f = sub[:, r <= ap].sum(1)
    use = (f > 0) & np.isfinite(f)
    assert np.all(np.diff(t[g][use]) > 0)
    med = np.median(f[use])
    diag = np.array(
        [
            x,
            y,
            meta["TIMEDEL"],
            len(t),
            len(f),
            med,
            np.nanmedian((t - d["TIME"]) * 86400),
        ]
    )
    return (t[g][use], 1e6 * (f[use] / med - 1), meta["TIMEDEL"]), diag, sub[use]


def pixel_test(s, curve):
    """Forced signal maps at conjunction and at each control phase."""
    from astropy.io import fits
    from astropy.wcs import WCS

    from obtain import TIC, file, products
    from pulse import T0, P, events, fit
    from testclock import offsets

    t, _, _ = curve
    with fits.open(file(TIC, s, products(TIC), "_tp.fits"), memmap=False) as h:
        a = h[1].data
        valid = np.flatnonzero(np.isfinite(a["TIME"]))
        i = valid[np.searchsorted(a["TIME"][valid], t - 1.0e-6)]
        assert max(abs(a["TIME"][i] - t)) < 1.0e-7
        f = a["FLUX"][i].astype(float)
        assert np.isfinite(f).all()
        ap = h[2].data & 2 != 0
        dx = a["POS_CORR1"][i].astype(float)
        dy = a["POS_CORR2"][i].astype(float)
        positions = np.array(
            [
                [RA, DEC],
                [102.0216139, -44.3059476],
                [101.9981786, -44.3282616],
                [101.9955586, -44.3225038],
                [102.0165504, -44.3222280],
                [102.0119541, -44.3170696],
                [102.0192429, -44.3145173],
                [102.0180687, -44.3168481],
                [102.0201467, -44.3152314],
            ]
        )
        xy = WCS(h[2].header).all_world2pix(positions, 0)
    med = np.median(f, axis=0)
    flux = f.reshape(len(t), -1)
    tot = med[ap].sum()
    # Remove small common pointing motions. Protect the orbital light from
    # leaking into the displacement terms during the regression.
    phase = (t - T0) * 2 * np.pi / P
    x = np.stack((np.ones(len(t)), dx, dy, dx * dx, dx * dy, dy * dy), axis=1)
    orbital = np.column_stack(
        [func(phase * j) for j in range(1, 5) for func in (np.cos, np.sin)]
    )
    X = np.column_stack((x, orbital))
    coef = np.linalg.lstsq(X, flux, rcond=None)[0]
    clean = flux - x @ coef[: x.shape[1]]

    def weights(off):
        _, _, parts = fit(curve, t0=T0 + off, full=True)
        w = np.zeros(len(t))
        idx = {n: j for n, _, j, _, _, ok in events(t, curve[2], t0=T0 + off) if ok}
        for n, _, u, _ in parts:
            w[idx[n]] = u
        return w / (w @ w)

    ws = np.array([weights(v) for v in np.r_[0, offsets()]])
    maps = ws @ clean * 1.0e6 / tot
    return {
        "xy": xy,
        "map": maps.reshape(-1, *med.shape),
        "mean": med,
        "tide": -coef[8].reshape(med.shape),
        "ap": ap,
        "raw": (ws @ flux @ ap.ravel()) * 1e6 / tot,
    }


def compare(d, shrink=0.2):
    """Compare the pulse location with the target and specific Gaia neighbors."""
    from scipy.ndimage import shift

    xy = d["xy"]
    f = d["map"]
    tide = d["tide"]
    template = np.maximum(tide, 0)
    v, u = np.indices(tide.shape)
    x, y = xy[0]
    template[np.hypot(u - x, v - y) > 2.6] = 0
    sims = f[1:].reshape(len(f) - 1, -1)
    std = np.std(sims, axis=0)
    # Covariance of off-phase maps with shrinkage to its diagonal.
    cov = (1 - shrink) * np.cov(sims.T) + shrink * np.diag(std**2)
    weight = np.linalg.inv(cov)
    profiles = []
    for dx, dy in xy - xy[0]:
        q = shift(template, (dy, dx), order=1, mode="constant", cval=0)
        profiles.append(q.ravel() / q.sum())
    models = np.stack(profiles)
    est = (
        f.reshape(len(f), -1)
        @ weight
        @ models.T
        / np.sum((models @ weight) * models, axis=1)
    )
    return est[0], np.sum((models @ weight) * models, axis=1)


def stamp(s):
    """Keep detector rows and the median field even for failed footprints."""
    import hashlib

    from pulse import fit

    with cut(s) as h:
        assert h[0].header["SECTOR"] == s
        a = h[1].data
        digest = hashlib.sha256()
        for k in ("TIME", "TIMECORR", "FLUX", "QUALITY"):
            digest.update(a[k].astype(">f8").tobytes())
        x, y, _t = position_time(h)
        img = np.nanmedian(a["FLUX"][a["QUALITY"] == 0], axis=0)
        row = h[1].header["2CRV5P"] + y
        out = {
            "sha": np.array(digest.hexdigest()),
            "field": img,
            "detector": np.r_[x, y, row, len(a)],
        }
        if s == 87:
            assert row > 2048 and np.all(img[1:11] == 0)
            return out
        cur, m, _ = image_curve(h)
        amps = np.array([fit(image_curve(h, ap)[0])[0] for ap in (2.5, 3.2, 4.0)])
        out.update(meta=m, amp=amps, t=cur[0], flux=cur[1].astype("float32"))
        return out


def images(curves):
    out = {}
    for s, c in curves.items():
        for k, v in pixel_test(s, c).items():
            if k == "map":
                v = v.astype("float32")
            out[f"pix{s}_{k}"] = v
    for s in [33, 34, 61, 87]:
        for k, v in stamp(s).items():
            out[f"ffi{s}_{k}"] = v
    return out


def locations(z, shrink=0.2):
    fits = []
    for s in (6, 7, 33, 34):
        prefix = f"pix{s}_"
        data = {k[len(prefix) :]: v for k, v in z.items() if k.startswith(prefix)}
        fits.append(compare(data, shrink))
    amp, prec = [np.array(v) for v in zip(*fits, strict=True)]
    mean = (amp * prec).sum(0) / prec.sum(0)
    fixed = np.maximum(0, mean) ** 2 * prec.sum(0)
    free = (np.maximum(0, amp) ** 2 * prec).sum(0)
    return mean, fixed, free
