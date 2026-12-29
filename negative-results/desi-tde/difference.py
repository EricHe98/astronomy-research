"""Small per-epoch public difference-image stamps, without archive jobs."""

import gzip
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.table import Table

HER = Path(__file__).resolve().parent
C = HER.parent.parent / "data/cache"
S = C / "stamps"
d = pd.read_csv(HER / "dispositions.csv", dtype={"targetid": str}).set_index("rank")


def url(r):
    s = str(r.filefracday)
    field = "%06d" % r.field
    return (
        f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{s[:4]}/{s[4:8]}/{s[8:]}/"
        f"ztf_{s}_{field}_{r.filtercode}_c{int(r.ccdid):02d}_o_q{int(r.qid)}_"
    )


def manifest(i):
    dest = S / f"{i}.txt"
    obj = d.loc[i]
    t = float(obj.min_mjd) + 2400000.5
    if not dest.exists():
        days = 140 if i == 18 else 65
        req = requests.get(
            "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci",
            params={
                "POS": f"{obj.target_ra:.8f},{obj.target_dec:.8f}",
                "WHERE": f"obsjd>{t - days} AND obsjd<{t + 65}",
            },
            timeout=60,
        )
        req.raise_for_status()
        assert b"QUERY_STATUS = 'OK'" in req.content
        dest.write_bytes(req.content)
    return Table.read(dest, format="ascii.ipac").to_pandas()


def collect(x):
    i, r = x
    obj = d.loc[i]
    key = f"{i}_{int(r.pid)}"
    try:
        for n in ("scimrefdiffimg.fits.fz", "diffimgpsf.fits"):
            file = S / f"{key}_{n[:3]}.fits"
            if file.exists():
                continue
            pars = (
                {"center": f"{obj.target_ra:.8f},{obj.target_dec:.8f}", "size": 0.02}
                if n.endswith("fz")
                else {}
            )
            resp = requests.get(url(r) + n, params=pars, timeout=50)
            resp.raise_for_status()
            b = resp.content
            if b.startswith(b"\x1f\x8b"):
                b = gzip.decompress(b)
            if not b.startswith(b"SIMPLE"):
                raise ValueError(b[:55])
            file.write_bytes(b)
        return 1
    except Exception as e:
        print("failed", key, str(e)[:100], flush=True)
        return 0


import warnings

from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import shift


def position(x, y, stamp, psf):
    """Free constant plus two slopes. Retain signed fluxes."""
    u, v = int(np.round(x)), int(np.round(y))
    if min(u, v, stamp.shape[0] - 1 - v, stamp.shape[1] - 1 - u) < 6:
        return np.full(3, np.nan)
    t = stamp[v - 6 : v + 7, u - 6 : u + 7].astype(float)
    # ZTF edge/fill patches can be finite with tiny variance and a
    # large DC offset. A local background plane would hide that.
    if t.shape != (13, 13) or not np.isfinite(t).all() or abs(np.median(t)) > 100:
        return np.full(3, np.nan)
    p = shift(psf, (y - v, x - u), mode="constant", order=3)[6:19, 6:19]
    a = np.arange(-6, 7)
    A = np.stack([p.ravel(), np.ones(t.size), np.tile(a, 13), np.repeat(a, 13)], 1)
    fit = np.linalg.pinv(A)
    b = fit @ t.ravel()
    g = t.ravel() - A @ b
    noise = 1.4826 * np.median(abs(g - np.median(g)))
    return np.array(
        [b[0], noise * np.linalg.norm(fit[0]), np.mean(g**2) ** 0.5 / max(0.001, noise)]
    )


def read(i, r):
    key = S / f"{i}_{int(r.pid)}"
    f, p = [key.with_name(key.name + "_" + a + ".fits") for a in ("sci", "dif")]
    if not (f.is_file() and p.is_file()):
        return
    z, h = fits.getdata(f, 1, header=True)
    psf = fits.getdata(p, 0).astype(float)
    assert psf.shape == (25, 25) and abs(psf.sum() - 1) < 0.005
    assert abs(h["OBSJD"] - r.obsjd) < 0.0001 and h["FILTER"][-1] == r.filtercode[-1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        w = WCS(h)
    ra, dec = d.loc[i, ["target_ra", "target_dec"]]
    x, y = map(float, w.world_to_pixel_values(ra, dec))
    if min(x, y, z.shape[1] - 1 - x, z.shape[0] - 1 - y) < 8:
        return None  # require complete central PSF stencil at chip edges
    east, north = w.all_world2pix(
        [[ra + 1 / 3600 / np.cos(np.radians(dec)), dec], [ra, dec + 1 / 3600]], 0
    ) - np.array([x, y])
    assert abs(np.linalg.det([east, north])) > 0.85
    return z, psf, x, y, east, north, h


def measurement(i, r):
    inp = read(i, r)
    if inp is None:
        return
    z, psf, x, y, e, n, h = inp
    grid = range(-2, 3)
    center = position(x, y, z, psf)
    blank = np.asarray(
        [
            position(x + 11 * dx, y + 11 * dy, z, psf)[0]
            for dx in grid
            for dy in grid
            if dx or dy
        ]
    )
    if not np.isfinite(center[0]) or np.isfinite(blank).sum() < 12:
        return
    sky = np.nanmedian(blank)
    extra = 1.4826 * np.nanmedian(abs(blank - sky))
    gain = 3631e6 * 10 ** (-0.4 * h["MAGZP"])
    flux = (center[0] - sky) * gain
    # Pipeline limit and empirical references are safeguards against
    # formal errors calculated from oversmoothed difference pixels.
    se = max(
        max(center[1], extra) * gain,
        3631e6 / 5 * 10 ** (-0.4 * h["MAGLIM"]),
        abs(flux) * 0.921 * h["MAGZPRMS"],
    )
    return [
        i,
        r.pid,
        r.obsjd - 2400000.5,
        r.filtercode,
        r.field,
        flux,
        se,
        center[1] * gain,
        sky * gain,
        center[2],
        np.isfinite(blank).sum(),
        r.seeing,
        h["MAGLIM"],
        int(h["INFOBITS"]),
    ]


def phot(rows):
    t = [measurement(i, r) for i, r in rows]
    a = pd.DataFrame(
        [b for b in t if b],
        columns="rank pid mjd band field flux se formal bg rms nblank seeing limit bits".split(),
    )
    a["day"] = np.floor(a.mjd)
    a["sn"] = a.flux / a.se
    a["lag"] = a.mjd - a["rank"].map(d.min_mjd)
    return a


def queued():
    tasks = {}
    for k in [283, 3, 1, 2, 8, 11, 9, 18]:
        tab = manifest(k)
        w = tab.obsjd - 2400000.5 - d.loc[k].min_mjd
        val = (
            (tab.infobits == 0)
            & (tab.seeing <= 3.5)
            & (tab.maglimit >= 19)
            & tab.filtercode.isin(["zg", "zr"])
        )
        # Follow all i exposures of rank 2 separately, including poor seeing.
        if k == 2:
            val |= tab.filtercode == "zi"
        if k in (18, 9):
            # Field overlap and high-cadence data. One deepest acceptable image a night and filter.
            center = -96 if k == 18 else 0
            val &= (w - center).abs() <= 35
            t = tab[val].copy()
            t["night"] = np.floor(t.obsjd - 0.5)
            tab = t.sort_values("maglimit", ascending=False).drop_duplicates(
                ["filtercode", "night"]
            )
        else:
            tab = tab[val]
        tab = tab.copy()
        tab["distance"] = abs(
            tab.obsjd - 2400000.5 - d.loc[k].min_mjd + (96 if k == 18 else 0)
        )
        tasks[k] = list(tab.sort_values("distance").itertuples())
        print("planned", k, len(tab), flush=True)
    for j in range(max(map(len, tasks.values()))):
        for k, v in tasks.items():
            if j < len(v):
                yield k, v[j]


def finish():
    S.mkdir(exist_ok=True, parents=True)
    u = list(queued())
    for rep in range(4):
        errors = 0
        for i, r in u:
            if (S / f"{i}_{r.pid}_dif.fits").exists() and (
                S / f"{i}_{r.pid}_sci.fits"
            ).exists():
                continue
            ok = collect((i, r))
            errors += not ok
            time.sleep(1.5 if ok else 5.0)
        print("round", rep, "failed", errors, flush=True)
        if errors == 0:
            break
        time.sleep(60.0)


def correlation(i, r, se):
    """Profile over position with an independent nonnegative brightness per image."""
    from scipy.ndimage import map_coordinates
    from scipy.signal import correlate2d

    im, psf, x, y, e, n, h = read(i, r)
    u, v = int(round(x)), int(round(y))
    R = min(10, u, v, im.shape[1] - 1 - u, im.shape[0] - 1 - v)
    y0, x0 = np.mgrid[-R : R + 1, -R : R + 1]
    cut = im[v - R : v + R + 1, u - R : u + R + 1].astype(float)
    if not np.isfinite(cut).all():
        return
    # The profile statistic is <r,p> / ||p|| after removing a plane from
    # both data and the displaced unit-flux PSF. Correlate template at each
    # integer shift and interpolate the matched response.
    design = np.stack([x0, y0, np.ones_like(x0)]).astype(float)

    def shiftmap(a, b):
        return correlate2d(a, b, mode="full")[R + 8 : R + 17, R + 8 : R + 17]

    plane = design.reshape(3, -1)
    res = (
        cut.ravel() - plane.T @ np.linalg.lstsq(plane.T, cut.ravel(), rcond=None)[0]
    ).reshape(cut.shape)
    p = shiftmap(res, psf)
    projection = sum(shiftmap(t, psf) ** 2 / (t * t).sum() for t in design)
    norm = np.sqrt(np.maximum(1e-10, shiftmap(design[-1], psf**2) - projection))
    pos = np.r_[x - u, y - v, e, n]
    zero = map_coordinates(norm, [[y - v + 4], [x - u + 4]], order=3)[0]
    scale = 3631e6 * 10 ** (-0.4 * h["MAGZP"])
    return np.r_[pos, (p / norm).ravel() * scale / se / zero]


def project(compact):
    from scipy.ndimage import map_coordinates

    x, y = compact[:2]
    e, n = compact[2:4], compact[4:6]
    grid = np.arange(-20, 21) * 0.10
    E, N = np.meshgrid(grid, grid)
    xx, yy = x + E * e[0] + N * n[0], y + E * e[1] + N * n[1]
    xy = np.stack([yy + 4, xx + 4])
    return map_coordinates(compact[6:].reshape(9, 9), xy, order=3)


def center_map(a, rows):
    sn = {}
    for i, r in rows:
        match = a.loc[(a["rank"] == i) & (a.pid == r.pid)]
        if match.empty:
            continue
        m = match.iloc[0]
        if (
            m.band == "zi"
            or (abs(m.lag + (96 if i == 18 else 0)) > 30 and i != 8)
            or not m.se > 0
            or m.nblank < 12
        ):
            continue
        q = correlation(i, r, m.se)
        if q is not None:
            sn[int(r.pid)] = q
    return sn


def locate(group, maps):
    g = group.loc[group.pid.isin(maps)]
    if len(g) == 0:
        return []

    def peak(x):
        v, u = np.unravel_index(np.argmax(x), x.shape)
        # A local parabola on each axis avoids quantizing the jackknife.
        if min(u, v, 40 - u, 40 - v) < 1:
            return (np.array([u, v]) - 20) * 0.1

        def refine(l, c, r):
            return (r - l) / (2 * max(1.0e-20, 2 * c - l - r))

        return 0.1 * np.array(
            [
                u - 20 + refine(*x[v, u - 1 : u + 2]),
                v - 20 + refine(*x[v - 1 : v + 2, u]),
            ]
        )

    q = np.stack([maps[i] for i in g.pid])
    # Night weight cap keeps a repeated field from dominating localization.
    val = (
        np.maximum(q, 0) ** 2
        / g.groupby("day").pid.transform("size").to_numpy()[:, None, None]
    )
    total = val.sum(0)
    xy = peak(total)
    cut = [peak(total - val[g.day.values == j].sum(0)) for j in g.day.unique()]
    err = (
        np.std(cut, axis=0) * np.sqrt(len(cut) - 1)
        if len(cut) > 1
        else np.full(2, np.nan)
    )
    return [
        len(g),
        len(cut),
        *xy,
        *err,
        total.max() - total[20, 20],
        np.max(np.abs(q[:, 20, 20] - g.sn.values)),
    ]


def fieldcheck():

    obj = d.loc[2]
    dest = C / "all_i.txt"
    if not dest.exists():
        r = requests.get(
            "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query",
            params=dict(
                catalog="ztf_objects_dr24",
                spatial="cone",
                objstr=f"{obj.target_ra:.9f} {obj.target_dec:+.9f}",
                radius=340,
                radunits="arcsec",
                outfmt="1",
                outrows=50000,
            ),
            timeout=60,
        )
        r.raise_for_status()
        assert b"RowsRetrieved" in r.content
        dest.write_bytes(r.content)
    a = Table.read(dest, format="ascii.ipac").to_pandas()
    assert len(a) < 50000
    b = a[
        (a.field == 476)
        & (a.filtercode == "zi")
        & (a.ngoodobsrel >= 20)
        & (a.dist > 20)
    ]

    b = b[(b.chisq < 2.5) & b.refmag.between(18.4, 20.35)].sort_values("oid")
    out = []
    for r in manifest(2).itertuples():
        if r.filtercode != "zi" or r.field != 476:
            continue
        fn = C / f"i_{r.pid}.fits"
        if not fn.exists():
            u = requests.get(
                url(r) + "scimrefdiffimg.fits.fz",
                params={
                    "center": f"{obj.target_ra:.8f},{obj.target_dec:.8f}",
                    "size": 0.2,
                },
                timeout=65,
            )
            u.raise_for_status()
            raw = (
                gzip.decompress(u.content)
                if u.content.startswith(b"\x1f\x8b")
                else u.content
            )
            assert raw.startswith(b"SIMPLE")
            fn.write_bytes(raw)
            time.sleep(2)
        z, h = fits.getdata(fn, 1, header=True)
        assert abs(h["OBSJD"] - r.obsjd) < 0.0001
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            w = WCS(h)
        X, Y = w.all_world2pix(b.ra.to_numpy(), b.dec.to_numpy(), 0)
        psf = fits.getdata(S / f"2_{r.pid}_dif.fits").astype(float)
        fx = (
            np.asarray([position(x, y, z, psf)[0] for x, y in zip(X, Y)])
            * 3631e6
            * 10 ** (-0.4 * h["MAGZP"])
        )
        for k, x in zip(b.itertuples(), fx):
            if np.isfinite(x):
                out.append([r.pid, k.oid, k.refmag, x])
    return pd.DataFrame(out, columns="pid oid refmag flux".split())


def correct(a, b):
    a = a.copy()
    for pid, g in b.groupby("pid"):
        assert len(g) >= 20
        err = 1.4826 * np.median(abs(g.flux - g.flux.median()))
        use = a.pid == pid
        # Subtraction of the stellar residual replaces the blank-sky centering.
        a.loc[use, "flux"] += a.loc[use, "bg"] - g.flux.median()
        a.loc[use, "se"] = np.maximum(a.loc[use, "se"], err)
    a["sn"] = a.flux / a.se
    return a


def repeat_images():
    """Post-hoc difference photometry on repeat-window triggers 2 and 18."""
    for i, k, field, band in [(2, 60479, 476, "zg"), (18, 58797, 545, "zr")]:
        obj = d.loc[i]
        dest = S / f"{i}_repeat.txt"
        if not dest.exists():
            req = requests.get(
                "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci",
                params={
                    "POS": f"{obj.target_ra:.8f},{obj.target_dec:.8f}",
                    "WHERE": f"field={field} AND obsjd BETWEEN {k + 2400000.5 - 10} AND {k + 2400000.5 + 70}",
                },
                timeout=200,
            )
            req.raise_for_status()
            assert b"QUERY_STATUS = 'OK'" in req.content
            dest.write_bytes(req.content)
        tab = Table.read(dest, format="ascii.ipac").to_pandas()
        for r in (
            tab[(tab.infobits == 0) & (tab.filtercode == band)]
            .sort_values("obsjd")
            .itertuples()
        ):
            yield i, r


def export():
    """Store measured fluxes, rejects, and local 9×9 position profiles."""
    u = list(queued())
    extra = list(repeat_images())
    a = phot(u + extra)
    b = fieldcheck()
    selected = set(a.pid)
    rejected = []
    for i, r in u + extra:
        if r.pid not in selected:
            available = all(
                (S / f"{i}_{r.pid}_{tag}.fits").exists() for tag in ("sci", "dif")
            )
            rejected.append(
                (
                    i,
                    r.pid,
                    r.obsjd - 2400000.5,
                    r.filtercode,
                    "mask/edge" if available else "archive",
                )
            )
    a["repeat"] = a.pid.isin([r.pid for i, r in extra])
    compact = center_map(a, u)

    def csv(x):
        return x.to_csv(index=False, lineterminator="\n")

    return {
        "images": csv(a),
        "field": csv(b),
        "rejected": csv(
            pd.DataFrame(rejected, columns="rank pid mjd band reason".split())
        ),
        "frame": np.array(list(compact)),
        "stencil": np.stack(list(compact.values())).astype("f4"),
    }


def replay(p):
    from io import StringIO

    a, b, reject = [
        pd.read_csv(StringIO(str(p[k]))) for k in ("images", "field", "rejected")
    ]
    assert a.pid.is_unique and not set(a.pid) & set(reject.pid)
    assert len(a) + len(reject) == 341 + 23 and (a.nblank >= 12).all()
    a = correct(a, b)
    maps = {j: project(row.astype(float)) for j, row in zip(p["frame"], p["stencil"])}
    s = a[~a.repeat]
    out = []
    for i, g in s.groupby("rank"):
        k = g[np.abs(g.lag + (96 if i == 18 else 0)) <= 30]
        out.append([i, *locate(k, maps)])
        if i == 8:
            out.append([800, *locate(g[g.lag <= 0], maps)])
    pos = pd.DataFrame(
        out, columns="rank frames days E N jackE jackN improvement mismatch".split()
    ).set_index("rank")
    return a, b, pos, reject


if __name__ == "__main__":
    finish()
    for row in repeat_images():
        collect(row)
    fieldcheck()
