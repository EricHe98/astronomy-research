"""Forced photometry on matched raw and unstacked calibrated DECam images."""

import hashlib
import json
import sys
import time

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS

from archive import DEC, RA, P

BASE = "https://astroarchive.noirlab.edu/api/"
ROOT = P / "blanco"
ROOT.mkdir(exist_ok=True)
CUTOFF = "2026-12-22"


def inventory(kind):
    params = dict(
        outfields="archive_filename md5sum ra_center dec_center caldat exposure ifilter proc_type obs_type prod_type EXPNUM release_date".split(),
        search=[
            ["instrument", "decam"],
            ["ra_center", 146.5, 150],
            ["dec_center", -39.75, -37.2],
            ["obs_type", "object"],
            ["prod_type", "image"],
            ["proc_type", kind],
        ],
    )
    dest = P / ("review-" + kind + ".json")
    if not dest.exists():
        r = requests.post(BASE + "adv_search/find/?limit=10000", json=params, timeout=150)
        r.raise_for_status()
        dest.write_bytes(r.content)
    rows = json.loads(dest.read_bytes())
    assert rows[0]["PARAMETERS"]["json_payload"] == params and len(rows) < 10001
    a = pd.DataFrame(rows[1:])
    a["dist"] = np.hypot((a.ra_center - RA) * np.cos(np.deg2rad(DEC)), a.dec_center - DEC)
    a = a[(a.dist < 1.17) & (a.release_date <= CUTOFF)].copy()
    a["version"] = a.archive_filename.str.endswith("_v1.fits.fz").astype(int)
    return a.sort_values(["EXPNUM", "version", "archive_filename"]).drop_duplicates(
        "EXPNUM", keep="last"
    )


def fetch(md5):
    result = ROOT / (md5 + ".fits.fz")
    if result.exists():
        return result
    temp = result.with_suffix(".part")
    for trial in range(3):
        try:
            with requests.get(BASE + "retrieve/" + md5 + "/", stream=True, timeout=(20, 160)) as r:
                r.raise_for_status()
                check = hashlib.md5(usedforsecurity=False)
                with temp.open("wb") as f:
                    for block in r.iter_content(1024 * 512):
                        f.write(block)
                        check.update(block)
                if check.hexdigest() != md5:
                    raise OSError("archive MD5 mismatch")
                temp.replace(result)
                return result
        except (OSError, requests.RequestException):
            if trial == 2:
                raise
            time.sleep(12 * 2**trial)


def locate(h):
    # WCS header only. Never use a detection to decide whether a star is on chip.
    for i in range(1, len(h)):
        ext = h[i]
        if not ext.is_image or ext.header.get("NAXIS") != 2:
            continue
        w = WCS(ext.header)
        if not w.has_celestial:
            continue
        x, y = w.all_world2pix([[RA, DEC]], 0, quiet=True)[0]
        ny, nx = ext.shape
        edge = min(x, nx - 1 - x, y, ny - 1 - y)
        if edge >= -0.5:
            return dict(hdu=i, ccd=ext.header["CCDNUM"], x=x, y=y, edge=edge)
    return {}


def acquire():
    a = inventory("instcal")
    raw = inventory("raw")
    print(len(a), "InstCal", len(raw), "raw", set(raw.EXPNUM) - set(a.EXPNUM))
    assert set(a.EXPNUM) == set(raw.EXPNUM), "Review unmatched raw or calibrated frames"
    # Interleave programs so a partial run can reveal missing coverage early.
    a["program"] = a.archive_filename.str.split("/").str[-2]
    a["order"] = a.groupby("program").cumcount()
    for row in a.sort_values(["order", "EXPNUM"]).itertuples():
        path = ROOT / (str(row.EXPNUM) + ".json")
        if path.exists():
            continue
        start = time.monotonic()
        try:
            with fits.open(fetch(row.md5sum)) as h:
                assert int(h[0].header["EXPNUM"]) == row.EXPNUM
                d = dict(
                    id=row.EXPNUM,
                    md5=row.md5sum,
                    name=row.archive_filename.split("/")[-1],
                    date=h[0].header["DATE-OBS"],
                    sec=h[0].header["EXPTIME"],
                    band=row.ifilter.split()[0],
                    **locate(h),
                )
            path.write_text(json.dumps(d))
            print(row.EXPNUM, d.get("ccd", "gap"), round(time.monotonic() - start, 1), flush=True)
        except Exception as err:
            print(row.EXPNUM, repr(err), flush=True)


def footprints():
    """Exclude only fields with complete metadata and a clear detector gap."""
    path = P / "review-hdus.json"
    if not path.exists():
        query = json.loads((P / "review-instcal.json").read_bytes())[0]["PARAMETERS"][
            "json_payload"
        ]
        query["outfields"] = (
            "archive_filename md5sum hdu:hdu_idx hdu:ra_center hdu:dec_center hdu:ra_min hdu:ra_max hdu:dec_min hdu:dec_max".split()
        )
        r = requests.post(
            BASE + "adv_search/find/?limit=15000&rectype=hdu", json=query, timeout=240
        )
        r.raise_for_status()
        path.write_bytes(r.content)
    rows = json.loads(path.read_bytes())
    assert len(rows) < 15001
    h = pd.DataFrame(rows[1:])
    edges = np.array(
        [
            pd.to_numeric(h["hdu:" + k], errors="coerce")
            for k in ("ra_min", "ra_max", "dec_min", "dec_max")
        ]
    )
    h["margin"] = np.max([edges[0] - RA, RA - edges[1], edges[2] - DEC, DEC - edges[3]], axis=0)
    s = h.groupby("md5sum").margin.agg(["min", "count", "size"])
    for row in inventory("instcal").itertuples():
        if row.md5sum not in s.index:
            continue
        test = s.loc[row.md5sum]
        if test["count"] == test["size"] and test["count"] >= 60 and test["min"] > 0.002:
            d = dict(
                id=row.EXPNUM,
                md5=row.md5sum,
                name=row.archive_filename.split("/")[-1],
                status="outside",
                gap_deg=test["min"],
            )
            (ROOT / (str(row.EXPNUM) + ".json")).write_text(json.dumps(d))


def acquire_raw():
    raw = inventory("raw").set_index("EXPNUM")
    todo = []
    for i in inventory("instcal").EXPNUM:
        path = ROOT / (str(i) + ".json")
        if path.exists() and json.loads(path.read_text()).get("status") == "outside":
            continue
        todo.append(i)
    for i in reversed(todo):
        try:
            path = fetch(raw.loc[i, "md5sum"])
            print(i, path.name, path.stat().st_size, flush=True)
        except (OSError, requests.RequestException) as err:
            print(i, repr(err), flush=True)


def original_pixels(file, hdr, shape):
    """Overscan subtract by row and amplifier. No use of calibrated pixel values."""
    import re

    with fits.open(file) as hdus:
        raw = hdus[hdr["EXTNAME"]]
        assert int(raw.header["CCDNUM"]) == int(hdr["CCDNUM"])
        values = raw.data.astype(float)

        def region(key):
            x1, x2, y1, y2 = map(int, re.findall(r"\d+", raw.header[key]))
            assert x1 <= x2 and y1 <= y2
            return values[y1 - 1 : y2, x1 - 1 : x2]

        halves = []
        # S chips put amplifier B at lower x and N chips put A there.
        # Order by the raw science columns instead of the amplifier names.
        amps = sorted("AB", key=lambda a: int(re.findall(r"\d+", raw.header["DATASEC" + a])[0]))
        for amp in amps:
            z = region("DATASEC" + amp)
            bias = np.median(region("BIASSEC" + amp)[:, 4:-4], axis=1)
            halves.append((z - bias[:, None]) * raw.header["GAIN" + amp] / hdr["GAINA"])
        image = np.hstack(halves)
        diff = np.array(image.shape) - np.array(shape)
        assert np.all((diff >= 0) & (diff <= 24) & (diff % 2 == 0))
        dy, dx = diff // 2
        return image[dy : dy + shape[0], dx : dx + shape[1]]


def references(band):
    from scipy.spatial import cKDTree

    from archive import NSC

    b = pd.read_csv(P / "neighbor.csv")
    xy = b.groupby("objectid")[["ra", "dec"]].median()
    xy.loc[NSC] = [RA, DEC]
    v = (xy.to_numpy() - [RA, DEC]) * [np.cos(np.deg2rad(DEC)) * 3600, 3600]
    xy["sep"] = np.hypot(*v.T)
    xy["isolation"] = cKDTree(v).query(v, 2)[0][:, 1]
    xy["mag"] = b[(b["filter"] == band) & (b["flags"] < 4)].groupby("objectid").mag_auto.median()
    xy["ref"] = (xy.sep > 30) & (xy.isolation > 5) & xy.mag.between(15.5, 20.0)
    return xy[xy.ref | (xy.sep < 30)].sort_values("sep").copy()


def photometry(d, raw=None):
    """Same celestial apertures for the source, its neighbors and field controls."""
    from archive import NSC

    ref = references(d["band"])
    with fits.open(ROOT / (d["md5"] + ".fits.fz")) as h:
        ext = h[d["hdu"]]
        hdr = ext.header
        w = WCS(hdr)
        xy = w.all_world2pix(ref[["ra", "dec"]].to_numpy(), 0, quiet=True)
        data = ext.data.astype(float)
    if raw is not None:
        data = original_pixels(raw, hdr, data.shape)
    ny, nx = data.shape
    ok = (np.minimum(xy, [nx - 1, ny - 1] - xy) > 23).all(axis=1)
    x, y = xy[ok].T
    b = ref[ok].copy()
    if NSC not in b.index or b.ref.sum() < 10:
        raise ValueError("edge or fewer than ten reference stars")

    # Fit only a common translation from comparison stars. No target centering.
    def stamp(x, y, r):
        u, v = np.meshgrid(np.arange(-r, r + 1), np.arange(-r, r + 1))
        i = u.ravel() + np.rint(x[:, None]).astype(int)
        j = v.ravel() + np.rint(y[:, None]).astype(int)
        return i - x[:, None], j - y[:, None], data[j, i]

    dx, dy, img = stamp(x, y, 7)
    core = np.hypot(dx, dy) < 6
    sky = np.nanmedian(np.where(~core, img, np.nan), axis=1)
    signal = np.maximum(0, img - sky[:, None]) * core
    good = b.ref.to_numpy() & (signal.sum(1) > 0)
    sx, sy = [np.median(((s * signal).sum(1)[good] / signal.sum(1)[good])) for s in [dx, dy]]
    if np.hypot(sx, sy) > 3:
        raise ValueError("field astrometry")
    dx, dy, img = stamp(x + sx, y + sy, 21)
    radius = np.hypot(dx, dy)
    annulus = (radius >= 13) & (radius < 21)
    sky = np.nanmedian(np.where(annulus, img, np.nan), axis=1)
    flux = img - sky[:, None]
    scatter = 1.4826 * np.nanmedian(np.where(annulus, abs(flux), np.nan), axis=1)
    result = []
    for label, r in [("seeing", np.clip(1.35 * hdr["FWHM"], 4.5, 9)), ("fixed", 6.0)]:
        aperture = np.clip(r + 0.5 - radius, 0, 1)
        area = aperture.sum(1)
        signal = (aperture * flux).sum(1)
        gain = min(hdr["GAINA"], hdr["GAINB"])
        noise = np.sqrt(
            scatter**2 * ((aperture**2).sum(1) + np.pi / 2 * area**2 / annulus.sum(1))
            + np.maximum(signal, 0) / gain
        )
        ratio = signal * 10 ** (0.4 * (b.mag.to_numpy() - 20))
        valid = b.ref.to_numpy() & np.isfinite(ratio) & (signal > 10 * noise)
        valid &= np.max(np.where(aperture > 0, img, -np.inf), axis=1) < 0.85 * hdr["SATURATE"]
        # Preserve a diagnostic flux for failed frames, even if it is negative.
        # The ten-star cut is applied below, before scoring.
        if valid.sum() < 3:
            raise ValueError("too few unsaturated reference stars")
        scale = np.median(ratio[valid])
        scatter0 = 1.4826 * np.median(abs(ratio[valid] / scale - 1))
        # Retain the full calibration scatter. Do not divide it by sqrt(N).
        err = np.hypot(noise / scale, np.maximum(0.01, scatter0) * abs(signal / scale))
        for j in np.flatnonzero(b.sep.to_numpy() < 30):
            result.append(
                dict(
                    star=b.index[j],
                    sep=b.sep.iloc[j],
                    ap=label,
                    radius=r,
                    x=x[j] + sx,
                    y=y[j] + sy,
                    dx=sx,
                    dy=sy,
                    nref=int(valid.sum()),
                    scatter=scatter0,
                    flux=signal[j] / scale,
                    error=err[j],
                )
            )
    return result


def sample(require_all=True):
    from astropy import units

    from archive import DAY, NSC
    from validate import EarthLocation, SkyCoord, Time, fraction

    obs = inventory("instcal")
    raw = inventory("raw").set_index("EXPNUM")
    old = pd.read_csv(P / "dates.csv").expnum.to_list()
    assert len(set(old)) == 23
    where = EarthLocation.from_geodetic(-70.815, -30.165, 2200.0)
    data, records = [], []
    for i in obs.EXPNUM:
        path = ROOT / (str(i) + ".json")
        if not path.exists():
            if require_all:
                raise FileNotFoundError(path)
            continue
        d = json.loads(path.read_bytes())
        d["raw_md5"] = raw.loc[i, "md5sum"]
        d["raw_name"] = raw.loc[i, "archive_filename"].split("/")[-1]
        d["catalog"] = i in old
        records.append(d)
        if "hdu" not in d:
            d.setdefault("status", "gap")
            continue
        if require_all:
            raw_header = fits.getheader(ROOT / (d["raw_md5"] + ".fits.fz"))
            calibrated = fits.getheader(ROOT / (d["md5"] + ".fits.fz"))
            for hdr in (raw_header, calibrated):
                assert int(hdr["EXPNUM"]) == i
                assert hdr["TIMESYS"] == "UTC" and hdr["DATE-OBS"] == d["date"]
                assert abs(hdr["EXPTIME"] - d["sec"]) < 0.001
            d["program"] = raw_header["PROPID"]
        u = Time(d["date"], scale="utc", location=where) + d["sec"] / 2 * units.s
        t = float(
            ((u.tdb + u.light_travel_time(SkyCoord(RA, DEC, unit="deg"))).jd - 2459000.5) * DAY
        )
        pred = fraction(np.array([t]), np.array([d["sec"]]))[0]
        for name, file in [("instcal", None), ("raw", ROOT / (d["raw_md5"] + ".fits.fz"))]:
            if file and not file.exists() and not require_all:
                continue
            try:
                rows = photometry(d, file)
            except ValueError as exc:
                d[name] = str(exc)
                continue
            d[name] = "measured" if min(row["nref"] for row in rows) >= 10 else "few references"
            for row in rows:
                data.append(
                    dict(
                        id=i,
                        source=name,
                        t=t,
                        dt=d["sec"],
                        band=d["band"],
                        campaign=int(u.mjd - 0.5),
                        catalog=d["catalog"],
                        pred=pred,
                        **row,
                    )
                )
    q = pd.DataFrame(data)
    q.to_csv(P / "forced.csv", index=False)
    (P / "coverage.json").write_text(json.dumps(records, indent=2))
    print(
        q[q.star.eq(NSC) & q.ap.eq("seeing")][
            ["id", "source", "nref", "flux", "error", "pred"]
        ].to_string(index=False)
    )
    return q


def compare_pixels(q):
    """Use out-of-dip flux parameters per band. Retain zero and negative count rates."""
    from archive import NSC
    from rivals import draws, pulse
    from validate import test

    models = json.loads((P / "ensembles.json").read_text())

    def compare(b):
        b = b.copy()
        # Normalize by a fixed per-band reference level for the scale
        # diagnostic. The predictive comparison below refits each baseline.
        base = b[b.catalog].copy()
        base["expected"] = 1 - base.pred
        base["xy"] = base.flux * base.expected / base.error**2
        base["xx"] = (base.expected / base.error) ** 2
        den = base.groupby("band").xx.sum()
        ref = base.groupby("band").xy.sum() / den
        v = b.band.map(ref)
        if np.any(v.isna() | (v <= 0)):
            return dict(n=len(b), status="no positive reference")
        b["loss"] = 1 - b.flux / v
        b["error"] = b.error / v
        return test(b)

    def predictive(b, floor=0.0, frozen_only=False):
        # For held-out images, integrate out each filter baseline trained
        # on the 23 previous frames. Use the full correlated error within
        # each band. No target-based inclusion and no additional fitting.
        from scipy.special import logsumexp

        t, dt, y, e = [b[k].to_numpy() for k in ("t", "dt", "flux", "error")]

        def marginal(pred, subset, noise):
            score = np.zeros(len(pred))
            for band in b.band.unique():
                take = (b.band.to_numpy() == band) & subset
                if not take.any():
                    raise ValueError("missing filter baseline")
                nights = b.campaign.to_numpy()[take]
                # Stress test a shared zero-point error per filter and night.
                # Use a common scale from the catalog-era exposures only.
                baseline = np.median(y[original & (b.band.to_numpy() == band)])
                cov = np.diag((noise * e[take]) ** 2) + (floor * baseline) ** 2 * np.equal.outer(
                    nights, nights
                )
                white = np.linalg.inv(np.linalg.cholesky(cov))
                f = (1 - pred[:, take]) @ white.T
                yy = white @ y[take]
                xx = np.sum(f * f, 1)
                score += (f @ yy) ** 2 / xx - np.log(xx)
            return score

        original = b.catalog.to_numpy()

        def forecast_points(pred):
            # Each check night lies outside the original six nights.
            # Marginalize the level, then use total variance over Gaia draws.
            days = b.campaign.to_numpy()
            assert not set(days[original]) & set(days[~original])
            check = {}
            for band in b.band.unique():
                old = original & b.band.eq(band).to_numpy()
                add = ~original & b.band.eq(band).to_numpy()
                if not add.any():
                    continue
                systematic = (floor * np.median(y[old])) ** 2
                cov = np.diag(e[old] ** 2) + systematic * np.equal.outer(days[old], days[old])
                w = np.linalg.inv(cov)
                f = 1 - pred[:, old]
                var = 1 / np.sum((f @ w) * f, axis=1)
                level = var * (f @ (w @ y[old]))
                for j in np.flatnonzero(add):
                    response = 1 - pred[:, j]
                    expected = level * response
                    variance = (
                        e[j] ** 2 + systematic + np.mean(response**2 * var) + np.var(expected)
                    )
                    check[str(b.id.iloc[j])] = dict(
                        mean=expected.mean(),
                        sigma=np.sqrt(variance),
                        residual_sigma=(y[j] - expected.mean()) / np.sqrt(variance),
                    )
            return check

        def scores(pred, noise=1.0):
            return marginal(pred, np.ones(len(y), bool), noise) - marginal(pred, original, noise)

        null = scores(np.zeros((1, len(y))))[0]
        noisy_null = scores(np.zeros((1, len(y))), 1.5)[0]
        fixed = scores(b.pred.to_numpy()[None, :])[0] - null
        out = dict(frozen_gain=fixed)
        if frozen_only:
            return out
        out["new_ids"] = b.id.to_numpy()[~original].tolist()
        out["constant"] = forecast_points(np.zeros((1, len(y))))
        for name in ("clock", "local", "other", "steady"):
            predictions = []
            for item in models:
                if item["name"] != name:
                    continue
                for method, v, bad in draws(item):
                    a = pulse(t, dt, v.T[:, :, None], item["shape"])
                    predictions.append((a - v[:, 5, None]) / (1 - v[:, 5, None]))
            pred = np.vstack(predictions)
            gain = scores(pred) - null
            noisy = scores(pred, 1.5) - noisy_null
            out[name] = dict(
                noisy_gain=2 * (logsumexp(0.5 * noisy) - np.log(len(noisy))),
                gain=2 * (logsumexp(0.5 * gain) - np.log(len(gain))),
                expected=pred.mean(0)[~original].tolist(),
                sd=pred.std(0)[~original].tolist(),
                points=forecast_points(pred),
            )
        labels = ("clock", "local", "other", "steady")
        for method, prior, tag in [
            ("gain", [0.25] * 4, "nominal"),
            ("noisy_gain", [0.02, 0.33, 0.32, 0.33], "skeptical"),
        ]:
            w = np.log(prior) + 0.5 * np.array([out[k][method] for k in labels])
            for k, v in zip(labels, np.exp(w - logsumexp(w))):
                out[k][tag] = v
        return out

    out = {}
    for (source, ap), part in q.groupby(["source", "ap"]):
        b = part[part.star.eq(NSC)].sort_values("id")
        scores = {}
        for label, sub in [
            ("old", b[b.catalog]),
            ("all", b),
            ("without2018", b[b.campaign != 58259]),
            ("new", b[~b.catalog]),
        ]:
            if label == "new":
                # If only one new frame exists in a band it carries no
                # leverage here. The separate transfer test includes it.
                tmp = sub.copy()
                tmp["catalog"] = True
                scores[label] = compare(tmp)
            else:
                scores[label] = compare(sub)
        scores["transfer"] = predictive(b)
        scores["night_floor"] = predictive(b, floor=0.05)
        scores["omit_2023"] = predictive(b[b.id != 1194211])
        scores["floor_omit_2023"] = predictive(b[b.id != 1194211], floor=0.05)
        scores["omit_each_new"] = {
            str(i): predictive(b[b.id != i], frozen_only=True)["frozen_gain"]
            for i in b[~b.catalog].id
        }
        scores["omit_each_night"] = {
            str(g): compare(b[b.campaign != g]) for g in b.campaign.unique()
        }
        scores["neighbours"] = {
            star: compare(s) for star, s in part[part.star.ne(NSC)].groupby("star")
        }
        out[source + "_" + ap] = scores
        print(source, ap, [(k, v.get("beta"), v.get("z")) for k, v in scores.items() if "n" in v])
    return out


def wide_r(d):
    """Independent positions and colors from DR4 for the influential r-band night."""
    import pyarrow.parquet as pq
    from astropy.time import Time
    from scipy.spatial import cKDTree

    from archive import SID

    dst = ROOT / ("field_" + str(d["id"]) + ".csv")
    if dst.exists():
        return pd.read_csv(dst, dtype={"source_id": str})
    files = sorted(P.glob("GaiaSource_9123_001_*.parquet"))
    if len(files) != 2:
        raise FileNotFoundError("Run archive.py for the Gaia position and color tables")
    cols = "source_id phot_g_mean_mag ra dec bp_rp pmra pmdec phot_variable_flag".split()
    b = pd.concat(
        [
            pq.read_table(
                f,
                columns=cols,
                filters=[
                    ("ra", ">", RA - 0.62),
                    ("ra", "<", RA + 0.62),
                    ("dec", ">", DEC - 0.50),
                    ("dec", "<", DEC + 0.50),
                ],
            ).to_pandas()
            for f in files
        ],
        ignore_index=True,
    )
    b["source_id"] = b.source_id.astype(str)
    dt = Time(d["date"], scale="utc").jyear - 2017.5
    b["ra"] += b.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.deg2rad(b.dec))
    b["dec"] += b.pmdec.fillna(0) * dt / 3.6e6
    xy = (b[["ra", "dec"]].to_numpy() - [RA, DEC]) * [np.cos(np.deg2rad(DEC)), 1.0]
    isolated = cKDTree(xy).query(xy, 2)[0][:, 1] * 3600 > 5
    good = isolated & (np.hypot(*xy.T) < 0.45) & b.phot_g_mean_mag.between(16.0, 20.8)
    good &= b.bp_rp.between(-0.6, 3.2) & b.phot_variable_flag.eq("NON_VARIABLE")
    b = b[good | b.source_id.eq(SID)]
    rows = []
    with fits.open(ROOT / (d["md5"] + ".fits.fz")) as h:
        for ext in h[1:]:
            if "CCDNUM" not in ext.header or "FWHM" not in ext.header:
                continue
            w = WCS(ext.header)
            ny, nx = ext.shape
            # Preselect around each sensor to keep memory bounded.
            ra, dec = w.all_pix2world([[nx / 2, ny / 2]], 0)[0]
            a = b[(abs(b.ra - ra) < 0.31) & (abs(b.dec - dec) < 0.23)].copy()
            if a.empty:
                continue
            xy = w.all_world2pix(a[["ra", "dec"]].to_numpy(), 0, quiet=True)
            ok = (np.minimum(xy, [nx - 1, ny - 1] - xy) > 23).all(axis=1)
            if ok.sum() < 10:
                continue
            x, y = xy[ok].T
            a = a.loc[ok, ["source_id", "phot_g_mean_mag", "bp_rp"]].copy()
            im = ext.data
            u, v = np.meshgrid(np.arange(-20, 21), np.arange(-20, 21))
            i = np.rint(x[:, None]).astype(int) + u.ravel()
            j = np.rint(y[:, None]).astype(int) + v.ravel()
            r = np.hypot(i - x[:, None], j - y[:, None])
            pix = im[j, i]
            sky = np.nanmedian(np.where(r >= 14, pix, np.nan), axis=1)
            radius = np.clip(1.5 * ext.header["FWHM"], 5, 9)
            a["counts"] = (np.clip(radius + 0.5 - r, 0, 1) * (pix - sky[:, None])).sum(1)
            a["sensor"] = ext.header["CCDNUM"]
            a["peak"] = np.max(np.where(r <= radius, pix, -np.inf), axis=1)
            rows.append(a[a.peak < 0.8 * ext.header["SATURATE"]])
    data = pd.concat(rows, ignore_index=True)
    assert len(data[data.source_id.eq(SID)]) == 1 and data.source_id.is_unique
    data.to_csv(dst, index=False)
    return data


def color_check(records):
    """Compare April 2023 to each other r image, calibrating detector pairs separately."""
    from scipy.optimize import least_squares

    from archive import SID

    fields = {r["id"]: wide_r(r) for r in records if r.get("band") == "r" and "hdu" in r}
    results = {}
    exposure = 1194211
    for i, f in fields.items():
        if i == exposure:
            continue
        a = fields[exposure].merge(f, on="source_id", suffixes=("", "_ref"), validate="1:1")
        a = a[(a.counts > 0) & (a.counts_ref > 0)].copy()
        a["pair"] = a.sensor * 100 + a.sensor_ref
        a["diff"] = np.log(a.counts / a.counts_ref)
        target = a[a.source_id.eq(SID)].iloc[0]
        field = a[~a.source_id.eq(SID)].copy()
        field = field[field.groupby("pair").pair.transform("size") >= 15]
        # Robust within-pair differencing. Remove throughput differences
        # before estimating how much colors shift the common scale.
        y = field["diff"] - field.groupby("pair")["diff"].transform("median")
        color = field.bp_rp - field.groupby("pair").bp_rp.transform("median")

        def slope(use):
            return least_squares(
                lambda v: ((y - color * v[0]) / 0.025).to_numpy()[use], [0.0], loss="soft_l1"
            ).x[0]

        beta = slope(np.ones(len(y), bool))
        chunks = field.sensor.unique()
        jack = [slope(field.sensor.ne(k)) for k in chunks]
        local = field[field.pair == target.pair]
        if len(local) < 15:
            raise ValueError("few common r controls")

        def response(b):
            z = local["diff"] - b * (local.bp_rp - target.bp_rp)
            return np.exp(target["diff"] - z.median())

        field["adjusted"] = field["diff"] - beta * field.bp_rp
        residual = field.adjusted - field.groupby("pair").adjusted.transform("median")
        use = abs(field.phot_g_mean_mag - target.phot_g_mean_mag) < 0.5
        controls = np.exp(residual[use])
        blue = np.exp(residual[field.bp_rp < 0.5])
        results[str(i)] = dict(
            stars=len(field),
            common=len(local),
            blue=len(blue),
            blue_median=float(blue.median()) if len(blue) > 0 else None,
            beta=beta,
            se_beta=np.std(jack) * np.sqrt(len(jack) - 1),
            no_color=response(0),
            ratio=response(beta),
            matched=len(controls),
            fraction_scatter=1.4826 * np.median(abs(controls - controls.median())),
            as_faint=int(sum(controls <= response(beta))),
        )
    return results


def check_flags(records, q):
    """Check every flagged pixel under each aperture and in the sky annulus."""
    from archive import NSC

    products = P / "review-products.json"
    if not products.exists():
        params = json.loads((P / "review-instcal.json").read_bytes())[0]["PARAMETERS"][
            "json_payload"
        ]
        params["search"] = [i for i in params["search"] if i[0] != "prod_type"]
        r = requests.post(BASE + "adv_search/find/?limit=10000", json=params, timeout=240)
        r.raise_for_status()
        products.write_bytes(r.content)
    v = json.loads(products.read_bytes())
    assert len(v) < 10001
    masks = {
        r["archive_filename"].split("/")[-1]: r["md5sum"]
        for r in v[1:]
        if r["prod_type"] == "dqmask"
    }
    for d in records:
        if "hdu" not in d:
            continue
        key = d["name"].replace("_ooi_", "_ood_")
        d["mask_md5"] = masks.get(key)
        if key not in masks:
            raise FileNotFoundError("Missing DECam quality mask " + key)
        stars = q[(q.id == d["id"]) & (q.star == NSC) & q.source.eq("instcal")]
        with fits.open(fetch(masks[key])) as h:
            ext = h[d["hdu"]]
            assert ext.header["CCDNUM"] == d["ccd"]
            image = ext.data
            for a in stars.itertuples():
                x, y = round(a.x), round(a.y)
                cut = image[y - 22 : y + 23, x - 22 : x + 23]
                ii, jj = np.where(cut != 0)
                r = np.hypot(ii + y - 22 - a.y, jj + x - 22 - a.x)
                source = r < a.radius + 0.5
                d["flags_" + a.ap] = int(source.sum())
                d["codes_" + a.ap] = np.unique(cut[ii[source], jj[source]]).tolist()
                d["flags_sky"] = int(np.sum((r >= 13) & (r < 21)))


def report():
    q = sample()
    records = json.loads((P / "coverage.json").read_text())
    check_flags(records, q)
    assert all(d.get("flags_seeing") == d.get("flags_fixed") == 0 for d in records if "hdu" in d)
    good = q.groupby(["id", "source"]).nref.transform("min") >= 10
    result = compare_pixels(q[good])
    result["r_color"] = color_check(records)
    # Include all extraction decisions, target points, and close stars.
    # No image pixels or absolute source counts enter version control.
    from archive import NSC

    result["coverage"] = records
    keep = "id source ap band t dt campaign catalog star sep radius dx dy nref scatter flux error pred".split()
    result["target"] = json.loads(
        q.loc[q.star == NSC, keep].to_json(orient="records", double_precision=12)
    )
    result["companions"] = json.loads(
        q.loc[
            (q.star != NSC) & (q.ap == "seeing"), ["id", "source", "star", "sep", "flux", "error"]
        ].to_json(orient="records")
    )

    def plain(v):
        if isinstance(v, dict):
            return {str(k): plain(x) for k, x in v.items()}
        if isinstance(v, list):
            return [plain(x) for x in v]
        if isinstance(v, (float, np.floating)) and not np.isfinite(v):
            return None
        if isinstance(v, np.generic):
            return v.item()
        return v

    (P / "image_scores.json").write_text(json.dumps(plain(result), indent=2, allow_nan=False))


if __name__ == "__main__":
    if "get" in sys.argv:
        inventory("instcal")
        footprints()
        acquire()
    elif "raw" in sys.argv:
        inventory("instcal")
        footprints()
        acquire_raw()
    elif "partial" in sys.argv:
        sample(False)
    else:
        report()
