"""Optional TESS check on the four 200-second views with no fitted phase."""

import hashlib
import io
import json
import os
import re
import time
from functools import lru_cache
from io import BytesIO
from urllib.parse import urljoin

import numpy as np
import pandas as pd
import requests
from astropy.constants import c
from astropy.io import fits
from astropy.wcs import WCS
from scipy.interpolate import CubicHermiteSpline
from scipy.ndimage import map_coordinates, median_filter

from archive import DAY, DEC, RA, P, nearby
from validate import fraction, projection

META = P / "header"
RAW = P / "pixels"
FOLLOW = P / "prf"
for d in (META, RAW, FOLLOW):
    d.mkdir(exist_ok=True)


def directions(ra, dec):
    r = np.deg2rad(ra)
    d = np.deg2rad(dec)
    return np.column_stack((np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)))


ROOT = "https://stpubdata.s3.amazonaws.com/tess/public/mast/"
S = requests.Session()


def cube(n, c, d):
    return f"tess-s{n:04}-{c}-{d}-cube"


def take(key, start, size, total=None, tag=None, allow_missing=False):
    # Fallback to whole-file transfer would be hundreds of GB. Always
    # require the requested byte interval before reading any part of it.
    assert 0 < size < 40000000 and start >= 0
    hdr = {"Range": "bytes=%d-%d" % (start, start + size - 1), "Accept-Encoding": "identity"}
    if tag is not None:
        hdr["If-Match"] = tag
    for i in range(6):
        try:
            with S.get(ROOT + key + ".fits", headers=hdr, timeout=(20, 100), stream=True) as r:
                if r.status_code == 404 and allow_missing:
                    return
                r.raise_for_status()
                assert r.status_code == 206 and int(r.headers["Content-Length"]) == size
                rng, actual = r.headers["Content-Range"].split("/")
                assert rng == "bytes %d-%d" % (start, start + size - 1)
                if total is not None:
                    assert int(actual) == total
                ver = r.headers["ETag"]
                if tag is not None:
                    assert ver == tag
                buf = r.content
                if len(buf) != size:
                    raise IOError("truncated range")
                return buf, int(actual), ver
        except (OSError, requests.RequestException) as exc:
            print("FFI retry", key, i, str(exc)[:125], flush=True)
            if i == 5:
                raise
            time.sleep(10 * 2**i)


def basics(key):
    f = META / (key + ".json")
    if f.is_file():
        return json.loads(f.read_bytes())
    r = take(key, 0, 5760, allow_missing=True)
    if r is None:
        return None
    b, n, etag = r
    g = BytesIO(b)
    h = fits.Header.fromfile(g)
    img = fits.Header.fromfile(g)
    assert h["NAXIS"] == 0 and img["NAXIS"] == 4 and img["BITPIX"] == -32
    assert img["NAXIS1"] == 2 and img["NAXIS3"] == 2136 and img["NAXIS4"] == 2078
    nt = img["NAXIS2"]
    # Sectors 97 and 98 cover four orbits, with up to 24,162 frames.
    assert 4000 < nt < 26000
    start = g.tell()
    end = start + ((img.data_size + 2879) // 2880) * 2880
    block = take(key, end, 2880 * 41, n, etag)[0]
    v = BytesIO(block)
    tab = fits.Header.fromfile(v)
    assert tab["XTENSION"] == "BINTABLE" and tab["NAXIS2"] == nt
    row = tab["NAXIS1"]
    pos = end + v.tell()
    assert end + v.tell() + ((tab.data_size + 2879) // 2880) * 2880 == n
    (META / (key + ".hdr")).write_bytes(block[: v.tell()])
    info = dict(key=key, total=n, tag=etag, start=start, nt=nt, table=pos, size=row)
    f.write_text(json.dumps(info))
    return info


def header(m):
    return fits.Header.fromstring((META / (m["key"] + ".hdr")).read_bytes())


def records(m, lo, n):
    assert lo >= 0 and lo + n <= m["nt"]
    tab = header(m)
    data = take(m["key"], m["table"] + m["size"] * lo, n * m["size"], m["total"], m["tag"])[0]
    # Rebuild the BINTABLE as a small FITS file. Astropy applies any
    # required integer offsets and decodes strings before we select fields.
    tab["NAXIS2"] = n
    base = fits.PrimaryHDU().header.tostring().encode("ascii")
    stream = BytesIO(base + tab.tostring().encode("ascii") + data + b"\x00" * ((-len(data)) % 2880))
    return fits.open(stream, memmap=False)


def make_wcs(r):
    h = fits.Header()
    for name in r.array.names:
        if name.startswith(("CD1_", "CD2_", "CRVAL", "CRPIX", "CTYPE", "A_", "B_", "AP_", "BP_")):
            if name.endswith("P") or name.endswith("DMAX"):
                continue
            val = r[name]
            if isinstance(val, str) or np.isfinite(val):
                h[name] = val
    h["NAXIS"] = 2
    h["NAXIS1"] = 2136
    h["NAXIS2"] = 2078
    return WCS(h, relax=True)


def get(key):
    dst = META / (key + ".wcs")
    if dst.exists():
        return WCS(fits.Header.fromstring(dst.read_bytes()), relax=True)
    m = basics(key)
    if m is None:
        return None
    for when in [0.37, 0.76, 0.145, 0.88, 0.50]:
        with records(m, int(m["nt"] * when), 48) as hd:
            t = hd[1].data
            j = np.flatnonzero(
                (t["DQUALITY"] == 0)
                & np.isfinite(t["CRPIX1"] + t["CRPIX2"] + t["CRVAL1"] + t["CRVAL2"])
            )
            if not len(j):
                continue
            r = t[j[0]]
            assert r["TIMESYS"] == "TDB" and r["BJDREFI"] == 2457000 and r["TIMEPIXR"] == 0.5
            assert abs((r["TSTOP"] - r["TSTART"]) * 86400.0 - 200) < 1.0
            assert cube(int(key[6:10]), int(r["CAMERA"]), int(r["CCD"])) == key
            w = make_wcs(r)
            h = w.to_header(relax=True)
            dst.write_bytes(h.tostring().encode("ascii"))
            return WCS(h, relax=True)
    raise ValueError("No good reference point " + key)


SPEED = c.value / 1000


def query(t0, t1):
    args = dict(
        COMMAND="-95",
        CENTER="500@0",
        OBJ_DATA="YES",
        MAKE_EPHEM="YES",
        EPHEM_TYPE="VECTORS",
        TIME_TYPE="TDB",
        REF_PLANE="FRAME",
        REF_SYSTEM="ICRF",
        VEC_TABLE="2",
        VEC_LABELS="NO",
        OUT_UNITS="KM-S",
        CSV_FORMAT="YES",
        START_TIME="JD" + str(2457000 + t0),
        STOP_TIME="JD" + str(2457000 + t1),
        STEP_SIZE="3 h",
    )
    r = requests.get(
        "https://ssd.jpl.nasa.gov/api/horizons.api",
        params=dict(format="text", **{k: "'" + s + "'" for k, s in args.items()}),
        timeout=(20, 100),
    )
    r.raise_for_status()
    return r.text


@lru_cache(maxsize=1)
def orbit():
    f = META / "horizons-tess-3h.txt"
    if not f.is_file():
        data = query(2820, 4390)
        if "$$EOE" not in data:
            raise IOError(data[-560:])
        f.write_text(data, encoding="utf8")
    data = f.read_text(encoding="utf8")
    assert "TESS" in data and "(-95)" in data and "System Barycenter (0)" in data
    assert "JDTDB" in data and "ICRF" in data and "KM-S" in data
    assert "GEOMETRIC cartesian" in data
    a = np.loadtxt(
        io.StringIO(data.split("$$SOE")[1].split("$$EOE")[0]),
        delimiter=",",
        usecols=[0, 2, 3, 4, 5, 6, 7],
    )
    a[:, 0] -= 2457000
    assert len(a) == 12561 and np.all(np.diff(a[:, 0]) == 0.125)
    return CubicHermiteSpline(a[:, 0], a[:, 1:4], a[:, 4:7] * 86400.0, extrapolate=False)


def position(t):
    r = orbit()(t)
    assert np.isfinite(r).all()
    return r / SPEED / 86400.0


OPT = 7
IMAGEAREA = OPT * OPT
HALF = OPT // 2


def clock(key):
    dest = META / (key + ".npz")
    if dest.is_file():
        with np.load(dest) as z:
            return {k: z[k] for k in z.files}
    m = basics(key)
    with records(m, 0, m["nt"]) as h:
        tab = h[1].data
        good = (tab["DQUALITY"] == 0) & np.isfinite(
            tab["CRVAL1"] + tab["CRVAL2"] + tab["TSTART"] + tab["BARYCORR"] + tab["TSTOP"]
        )
        idx = np.flatnonzero(good)
        assert len(idx) > 100
        rows = tab[good]
        assert (rows["TIMESYS"] == "TDB").all() and (rows["BJDREFI"] == 2457000).all()
        assert (rows["TIMEPIXR"] == 0.5).all() and (rows["BJDREFF"] == 0).all()
        exposure = (rows["TSTOP"] - rows["TSTART"]) * 86400.0
        assert np.max(abs(exposure - 200)) < 1.0
        local = (rows["TSTART"] + rows["TSTOP"]) * 0.5 - rows["BARYCORR"]
        assert (np.diff(local) > 0).all()
        xyz = position(local)
        delta = []
        # Check the archived correction at the reference pixel on
        # separated frames, including the two ends of the run.
        for j in np.linspace(0, len(rows) - 1, 12, dtype=int):
            row = rows[j]
            w = make_wcs(row)
            ref = w.all_pix2world([[row["BTC_PIX1"], row["BTC_PIX2"]]], 1)[0]
            n = directions(*ref)[0]
            delta.append(86400 * (xyz[j] @ n - row["BARYCORR"]))
        assert max(abs(x) for x in delta) < 0.3, (key, delta)
        v = dict(idx=idx, local=local, xyz=xyz, exposure=exposure, delay=np.array(delta))
        tmp = dest.with_suffix(f".{os.getpid()}.part.npz")
        np.savez_compressed(tmp, **v)
        tmp.replace(dest)
    return v


def get_pixels(r):
    f = RAW / (r.tag + ".npz")
    if f.exists():
        return
    m = basics(r.key)
    u = clock(r.key)
    # Camera image dimensions are in reverse order in NumPy. The
    # contiguous segment for adjacent columns contains all cadence pairs.
    x0 = int(np.rint(r.x)) - HALF
    y0 = int(np.rint(r.y)) - HALF
    assert min(x0 - 44, y0) >= 0 and x0 + OPT <= 2092 and y0 + OPT <= 2048
    stride = m["nt"] * 2 * 4
    chunk = []
    h = hashlib.sha256()
    for j in range(OPT):
        offset = m["start"] + stride * ((y0 + j) * 2136 + x0)
        data = take(r.key, offset, OPT * stride, m["total"], m["tag"])[0]
        h.update(data)
        chunk.append(np.frombuffer(data, ">f4").reshape(OPT, m["nt"], 2)[:, u["idx"], :])
    a = np.stack(chunk).reshape(IMAGEAREA, len(u["idx"]), 2).transpose(1, 0, 2)
    assert np.issubdtype(a.dtype, np.floating)
    t = u["local"] + u["xyz"] @ directions(r.alpha, r.delta)[0]
    assert (np.diff(t) > 0).all()
    tmp = f.with_suffix(f".{os.getpid()}.partial.npz")
    np.savez(
        tmp,
        t=t,
        flux=a[:, :, 0].copy(),
        error=a[:, :, 1].copy(),
        dt=u["exposure"],
        x=r.x - x0,
        y=r.y - y0,
        sha=h.hexdigest(),
    )
    tmp.replace(f)
    time.sleep(0.25)


def pixels(tag):
    with np.load(RAW / (tag + ".npz")) as a:
        return {k: a[k] for k in a.files}


def cached(url, dest):
    if not dest.exists():
        r = requests.get(url, timeout=(20, 120))
        r.raise_for_status()
        if dest.suffix == ".fits":
            assert r.content.startswith(b"SIMPLE")
        dest.write_bytes(r.content)
    return dest


PRFS = "https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/"


def flight(cam, ccd, px, py):
    base = PRFS + f"cam{cam}_ccd{ccd}/"
    p = cached(base, FOLLOW / f"prfs{cam}_{ccd}.html")
    files = {}
    for url in re.findall(r'href="([^"]+)"', p.read_text(encoding="utf8")):
        r = re.fullmatch(r"tess\d+-prf-\d-\d-row(\d+)-col(\d+)[.]fits", url)
        if r:
            files[(int(r[2]), int(r[1]))] = url

    def bracket(k, where):
        z = np.unique([t[k] for t in files])
        i = np.searchsorted(z, where)
        assert 0 < i < len(z)
        frac = (where - z[i - 1]) / (z[i] - z[i - 1])
        return [(z[i - 1], 1 - frac), (z[i], frac)]

    prf = np.zeros((117, 117))
    for x, u in bracket(0, px):
        for y, v in bracket(1, py):
            key = files[(x, y)]
            val = fits.getdata(cached(urljoin(base, key), FOLLOW / key))
            prf += u * v * val
    return prf


YY, XX = np.indices((OPT, OPT), dtype=float).reshape(2, -1)


def weights(a):
    dx = XX - float(a["x"])
    dy = YY - float(a["y"])
    profile = np.exp(-0.5 * (dx * dx + dy * dy) / 0.74**2)
    profile /= profile.sum()
    u = a["flux"]
    e = a["error"]
    fine = np.isfinite(u) & np.isfinite(e) & (e > 0)
    keep = fine.mean(0) >= 0.97
    if keep.sum() < 32 or np.sum(profile[keep]) < 0.85:
        return
    take = fine[:, keep].all(1)
    if sum(take) < 3000:
        return
    # Estimate flux differences, allowing a constant sky and gradient
    # across the aperture. Use fixed inverse variance weights. Do not
    # let a change in pointing or a bright event change the aperture.
    design = np.column_stack([profile, np.ones_like(profile), dx, dy])[keep]
    sig = np.median(e[take][:, keep], axis=0)
    w = 1 / np.maximum(sig, 0.45 * np.median(sig))
    coeff = np.linalg.pinv(design * w[:, None])[0] * w
    assert np.max(abs(coeff @ design - [1, 0, 0, 0])) < 1.0e-6
    wide = np.zeros(len(profile))
    wide[keep] = coeff
    return take, keep, wide


def profile(r, a, ra=RA, dec=DEC):
    cam, ccd = map(int, r.key.split("-")[2:4])
    pr = flight(cam, ccd, r.x + 1, r.y + 1)
    dx, dy = get(r.key).world_to_pixel_values(np.asarray(ra), np.asarray(dec))
    cx, cy = float(a["x"]) + dx - r.x, float(a["y"]) + dy - r.y
    return map_coordinates(pr, [58 + 9 * (YY - cy), 58 + 9 * (XX - cx)], order=1, mode="constant")


def chunk(r):
    a = pixels(r.tag)
    use, take, _ = weights(a)
    target = profile(r, a)[take]
    assert target.sum() > 0.6
    t = a["t"][use]
    dt = a["dt"][use]
    im = a["flux"][use][:, take].astype(float)
    err = a["error"][use][:, take].astype(float)
    z = np.column_stack([target, np.ones(take.sum()), XX[take] - 3.0, YY[take] - 3.0])
    s = np.median(err, axis=0)
    inv = 1.0 / np.maximum(s, 0.5 * np.median(s))
    coeff = np.linalg.pinv(z * inv[:, None])[0] * inv
    # A flight-profile flux estimate in electrons/second with a local sky
    # and gradient. Estimate slow changes without using any orbital phases.
    f = im @ coeff
    e = np.sqrt((err**2) @ (coeff**2))
    h = f - median_filter(f, size=43, mode="nearest")
    scale = 1.4826 * np.median(abs(h))
    ok = (abs(h) < 5 * np.maximum(scale, e)) & (e < 4 * np.median(e))
    t0 = (t - 2000.5) * DAY
    day = np.floor(t - t.min()).astype(int)
    pred = fraction(t0, dt)
    clear = fraction(t0, dt, blur=False)
    image = []
    rows = []
    for g in np.unique(day):
        u = (day == g) & ok
        if sum(u) < 60:
            continue
        y = f[u]
        tau = t[u] - np.mean(t[u])
        w = 1.0 / e[u] ** 2
        design = np.column_stack([np.ones(sum(u)), tau, tau**2])
        m = np.linalg.solve(design.T @ (w[:, None] * design), design.T * w)
        res = y - design @ (m @ y)
        keep = abs(res) < 5 * np.maximum(e[u], 1.4826 * np.median(abs(res)))
        j = np.flatnonzero(u)[keep]
        w = w[keep]
        y = y[keep]
        design = design[keep]
        m = np.linalg.solve(design.T @ (w[:, None] * design), design.T * w)
        # Remove the same time basis from the model and data.
        X = pred[j] - design @ (m @ pred[j])
        X2 = clear[j] - design @ (m @ clear[j])
        obs = design @ (m @ y) - y
        floor = max(1.0, 1.4826 * np.median(abs(obs) * np.sqrt(w)))
        w /= floor**2
        img = im[j]
        image.append((design @ (m @ img) - img).T @ (X * w))
        rows.append(
            dict(
                sector=r.sector,
                day=g,
                n=len(j),
                center=np.mean(t[j]),
                err=np.median(e[j]),
                floor=floor,
                xy=(X * w) @ obs,
                xx=(X * w) @ X,
                xyclear=(X2 * w) @ obs,
                xxclear=(X2 * w) @ X2,
                timing=np.median(projection(t0[j])),
                variation=np.std(pred[j]),
            )
        )
    x = pd.DataFrame(rows)
    np.savez(
        P / f"response{r.sector}.npz",
        a=np.array(image),
        norm=x.xx.to_numpy(),
        prf=target,
        coeff=coeff,
        take=take,
        err=s,
    )
    print(
        r.sector,
        "available",
        len(t),
        "retained",
        x.n.sum(),
        "rate",
        round(float(np.median(f)), 2),
        "noise",
        round(scale, 2),
        round(float(np.median(e)), 2),
        "template SD",
        round(float(np.std(pred)), 4),
        "time uncertainty",
        round(x.timing.median(), 1),
        flush=True,
    )
    return x


def score(x, col=""):
    a = x["xy" + col].to_numpy()
    b = x["xx" + col].to_numpy()
    v = a.sum() / b.sum()

    def error(group):
        q = pd.DataFrame(dict(a=a, b=b, j=group)).groupby("j")[["a", "b"]].sum()
        if len(q) <= 1:
            return np.nan
        y = (a.sum() - q.a) / (b.sum() - q.b)
        return np.std(y) * np.sqrt(len(q) - 1)

    sector = error(x.sector.to_numpy())
    week = error(np.floor(x.center.to_numpy() / 7.0))
    day = error(np.arange(len(x)))
    e = 1.0 / np.sqrt(b.sum())
    err = max(e, day, week, sector)
    return dict(
        n=x.n.sum(),
        days=len(x),
        rate=v,
        formal=e,
        daily=day,
        weekly=week,
        season=sector,
        error=err,
        z=v / err,
        gain=2 * 1.2 * a.sum() - 1.2**2 * b.sum(),
    )


def sectors():
    out = []
    for sector, camera, ccd in [(62, 2, 2), (63, 2, 1), (89, 2, 2), (99, 2, 1)]:
        name = cube(sector, camera, ccd)
        w = get(name)
        years = 2022.75 + (sector - 56) * 27.4 / 365.25 - 2016.0
        ra = RA + years * 1.118487 / 3.6e6 / np.cos(np.deg2rad(DEC))
        dec = DEC + years * 0.483835 / 3.6e6
        x, y = w.world_to_pixel_values(ra, dec)
        out.append(
            dict(
                tag="J0952_" + str(sector),
                sector=sector,
                key=name,
                alpha=ra,
                delta=dec,
                x=float(x),
                y=float(y),
            )
        )
    return pd.DataFrame(out)


def localization(rows):
    # Compare the fixed spatial patterns. A noisy index near zero cannot
    # distinguish sources much closer than a TESS pixel.
    allstars = nearby()
    for obj in allstars.itertuples():
        num = den = 0.0
        for r in rows.itertuples():
            a = pixels(r.tag)
            z = np.load(P / f"response{r.sector}.npz")
            pr = profile(r, a, obj.ra, obj.dec)[z["take"]]
            err = z["err"]
            # Project out the local sky and its gradients with the same
            # fixed errors used in the time series.
            u = np.stack([np.ones_like(XX), XX - 3.0, YY - 3.0], 1)[z["take"]]
            iw = 1.0 / np.maximum(err, 0.5 * np.median(err))
            b = pr - u @ np.linalg.lstsq(u * iw[:, None], pr * iw, rcond=None)[0]
            v = iw**2 * b
            scale = z["coeff"] @ (z["coeff"] * err**2)
            num += z["a"].sum(0) @ v * scale
            den += z["norm"].sum() * (pr @ v) * scale
        print(
            obj.source_id,
            "offset",
            round(obj.sep, 2),
            "rate",
            round(num / den, 3),
            "formal",
            round(den**-0.5, 3),
        )


def run():
    rows = sectors()
    for r in rows.itertuples():
        get_pixels(r)
    q = pd.concat([chunk(r) for r in rows.itertuples()], ignore_index=True)
    q.to_csv(P / "ffi.csv", index=False)
    s = {"all": score(q), "unblurred": score(q, "clear")}
    for sec, y in q.groupby("sector"):
        s[sec] = score(y)
        s["skip" + str(sec)] = score(q[q.sector != sec])
    print(pd.DataFrame(s).T.round(3).to_string())
    localization(rows)


if __name__ == "__main__":
    run()
