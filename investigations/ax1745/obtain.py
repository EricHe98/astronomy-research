"""Public HEASARC products, staged by cohort. Only rebuilds use the network."""

from pathlib import Path
import requests, re, time, hashlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/ax1745"
WORK = C / "replay"
HOST = "https://heasarc.gsfc.nasa.gov/FTP/"
TRAIN = ["0743630901", "0743630801", "0402430301"]


def directory(obs):
    if len(obs) == 10:
        return HOST + f"xmm/data/rev0/{obs}/PPS/"
    return HOST + f"chandra/data/byobsid/{obs[-1]}/{int(obs)}/primary/"


def products(obs):
    p = C / (obs + ".html")
    C.mkdir(exist_ok=True, parents=True)
    if not p.exists():
        r = requests.get(directory(obs), timeout=55)
        r.raise_for_status()
        if "<a href=" not in r.text:
            raise ValueError(obs)
        p.write_bytes(r.content)
    s = p.read_text("utf8")
    pat = (
        "P" + obs + r"(?:PN|M1|M2)\w{4}[MP]IEVLI\d+.FTZ"
        if len(obs) == 10
        else r"acisf\d+N\d+_evt2.fits.gz"
    )
    return sorted(set(re.findall('href="(' + pat + ')"', s)))


def fetch(pair):
    obs, name = pair
    p = C / name
    if p.exists():
        return p
    for i in range(4):
        try:
            url = directory(obs) + name
            part = p.with_suffix(p.suffix + ".part")
            with requests.get(url, timeout=(20, 140), stream=True) as r:
                r.raise_for_status()
                with part.open("wb") as f:
                    for v in r.iter_content(1024**2):
                        f.write(v)
                if "Content-Length" in r.headers and not r.headers.get(
                    "Content-Encoding"
                ):
                    assert part.stat().st_size == int(r.headers["Content-Length"])
            with fits.open(part) as h:
                e = h["EVENTS"]
                assert e.header["NAXIS2"] >= 0 and int(e.header["OBS_ID"]) == int(obs)
            part.replace(p)
            print(name, p.stat().st_size, flush=True)
            return p
        except Exception as e:
            print(obs, name, str(e)[:150], flush=True)
            if i == 3:
                raise
            time.sleep(2 + i * 2)


def get(ids, channels=("PN",)):
    jobs = []
    for obs in ids:
        files = products(obs)
        print(obs, len(files), flush=True)
        jobs.extend(
            (obs, n) for n in files if n.startswith("acis") or n[11:13] in channels
        )
    with ThreadPoolExecutor(3) as pool:
        return list(pool.map(fetch, jobs))


from clocks import DAY, T0, cycles, pred
import json
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.wcs import WCS
from astropy.utils import iers

iers.conf.auto_download = False
AX = SkyCoord("17h45m35.64s -29d01m33.89s")


def correction(times, ref):
    # Local mission seconds (TT). Geocentre approximation, satellite term <0.6 s.
    t = Time(ref, times / DAY, format="mjd", scale="tt")
    return (
        (t.tdb.jd1 - 2400000.5 - T0 + t.tdb.jd2) * DAY
        - times
        + get_body_barycentric("earth", t).xyz.T.to_value("au")
        @ AX.cartesian.xyz.value
        * 499.004784
    )


def position(e):
    w = WCS(naxis=2)
    for q, k in [
        ("ctype", "TCTYP"),
        ("cdelt", "TCDLT"),
        ("crpix", "TCRPX"),
        ("crval", "TCRVL"),
    ]:
        setattr(
            w.wcs,
            q,
            [
                e.header[k + str([s.upper() for s in e.columns.names].index(t) + 1)]
                for t in ["X", "Y"]
            ],
        )
    x, y = w.all_world2pix(AX.ra.deg, AX.dec.deg, 1)
    return float(x), float(y), abs(w.wcs.cdelt[0]) * 3600


def extract(obs, path):
    ch = len(obs) != 10
    with fits.open(path) as h:
        e = h["EVENTS"]
        b = e.header
        assert (
            b["TIMESYS"] == "TT"
            and b["TIMEUNIT"] == "s"
            and b.get("TIMEZERO", 0) == 0
            and b.get("TIMEREF", "LOCAL") == "LOCAL"
        )
        ref = b["MJDREF"] if "MJDREF" in b else b["MJDREFI"] + b["MJDREFF"]
        a, z = b["TSTART"], b["TSTOP"]
        ts = np.linspace(a - 120, z + 120, 2 + int((z - a) / 240))
        cor = correction(ts, ref)

        def rel(t):
            return t + np.interp(t, ts, cor)

        x, y, scale = position(e)
        frame = b["TIMEDEL"] if ch else b.get("FRMTIME", 2600) / 1000
        inst = "ACIS" if ch else path.name[11:13]
        ccd = "ccd_id" if ch else "CCDNR"
        r = 8 if ch else 40
        nearest = np.inf
        samples = []
        for lo in range(0, len(e.data), 500000):
            d = e.data[lo : lo + 500000]
            dr = (d["x"] - x) * scale
            dy = (d["y"] - y) * scale
            dist = np.hypot(dr, dy)
            if ch:
                nearest = min(nearest, float(np.nanmin(dist)))
            keep = dist <= r * 2
            if not ch:
                keep &= (d["FLAG"] == 0) & (d["PATTERN"] <= (4 if inst == "PN" else 12))
            en = d["energy"] if ch else d["PI"]
            keep &= (en >= 2000) & (en < (8000 if ch else 10000))
            samples.append(
                np.array(
                    [
                        d["time"][keep],
                        dist[keep],
                        en[keep],
                        d[ccd][keep],
                        dr[keep],
                        dy[keep],
                    ]
                )
            )
        t, dist, en, chip, dx, dy = np.concatenate(samples, axis=1)
        core = dist < r / 2
        mode = (
            int(
                np.bincount(
                    chip[core if core.any() else dist <= r].astype(int)
                ).argmax()
            )
            if (dist <= r).any()
            else None
        )
        start, end = rel(a), rel(z)
        row = dict(
            obsid=obs,
            inst=inst,
            file=path.name,
            utc=b["DATE-OBS"],
            start=start,
            end=end,
            frame=frame,
            chip=mode,
            counts=int((dist <= r).sum()),
            x=x,
            y=y,
            sha256=digest(path),
        )
        if ch:
            row["nearest_arcsec"] = nearest
            row["nrows"] = b["NROWS"]
        if mode is None:
            return row, None
        if ch:
            g = next(i for i in h if i.name == "GTI" and i.header.get("CCD_ID") == mode)
        else:
            g = h[f"STDGTI{mode:02}"]
        gt = rel(np.array([g.data["START"], g.data["STOP"]]).T)
        start0 = int(np.floor(start))
        edges = np.arange(start0, int(np.ceil(end)) + 1)
        live = np.zeros(len(edges) - 1)
        for l, u in gt:
            m = max(0, int(l - start0))
            n = min(len(live), int(u - start0) + 1)
            if n > m:
                live[m:n] += np.clip(
                    np.minimum(edges[m + 1 : n + 1], u) - np.maximum(edges[m:n], l),
                    0,
                    1,
                )
        assert live.max() < 1.0001
        t = rel(t)
        src = (dist <= r) & (chip == mode)
        row.update(
            dict(
                left=start0,
                on=int(src.sum()),
                core=int(core.sum()),
                seconds=live.sum(),
                dx=np.median(dx[core]) if core.any() else None,
                dy=np.median(dy[core]) if core.any() else None,
            )
        )
        bg = (dist >= 1.25 * r) & (dist <= 2 * r)

        def hist(k):
            return np.histogram(t[k], edges)[0]

        data = np.array(
            [
                np.rint(live * 1000),
                hist(src),
                hist(src & (en >= 5000)),
                hist(src & (dist >= (1.5 if ch else 12))),
                hist(bg),
                hist(src & core),
            ]
        )
        assert data.max() < 65535 and data.min() >= 0
        return row, data.astype("uint16")


def build(pairs, stem):
    rows = []
    arrays = {}
    for obs, path in sorted(pairs):
        row, data = extract(obs, path)
        row["key"] = "f%03d" % len(rows)
        rows.append(row)
        if data is not None:
            arrays[row["key"]] = data
        print(
            obs,
            row["inst"],
            row["utc"],
            row["chip"],
            row["counts"],
            row.get("on"),
            row.get("seconds"),
            list(cycles(row["start"], row["end"], 650)),
            flush=True,
        )
    np.savez_compressed(WORK / (stem + ".npz"), **arrays)
    (WORK / (stem + ".json")).write_text(
        json.dumps(rows, indent=1, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )


def cohort(ids, stem, channels=("PN",)):
    get(ids, channels)
    pairs = [
        (o, C / n)
        for o in ids
        for n in products(o)
        if n.startswith("acis") or n[11:13] in channels
    ]
    assert all(any(o == k for k, _ in pairs) for o in ids)
    build(pairs, stem)


def roster():
    from astropy.table import Table
    import io

    rows = []
    for table in ["xmmmaster", "chanmaster", "numaster"]:
        q = f"SELECT TOP 4000 * FROM {table} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',266.416,-29.018,0.15))"
        r = requests.get(
            "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync",
            params=dict(LANG="ADQL", REQUEST="doQuery", QUERY=q),
            timeout=90,
        )
        r.raise_for_status()
        t = Table.read(io.BytesIO(r.content), format="votable")
        t.convert_bytestring_to_unicode()
        d = t.to_pandas()
        d = d[
            (d.public_date > 1000)
            & (d.public_date <= 61403)
            & (d.time >= 59945)
            & (d.time < 61404)
        ]
        for x in d.itertuples():
            Ch = table == "chanmaster"
            obs = str(int(x.DataLinkID)).zfill(5 if Ch else 10)
            j = "chandra" if Ch else ("discovery" if x.time < 60676 else "later")
            if table == "numaster":
                j = "nustar"
            rows.append(
                dict(
                    obsid=obs,
                    cohort=j,
                    pointing=x.name.strip(),
                    utc_mjd=round(x.time, 6),
                    end_est=round(x.time + x.exposure / DAY if Ch else x.end_time, 6),
                    mode=(
                        x.detector
                        if Ch
                        else (x.observation_mode if j == "nustar" else x.pn_mode)
                    ),
                    public=int(x.public_date),
                )
            )
    return pd.DataFrame(rows).sort_values("utc_mjd")


def ids(stem):
    d = pd.read_csv(ROOT / "roster.csv", dtype={"obsid": str})
    return d.obsid[d.cohort == stem].tolist()


def nuurl(o, c, suffix="gti.fits.gz"):
    return HOST + f"nustar/data/obs/{o[1:3]}/{o[0]}/{o}/event_cl/nu{o}{c}01_{suffix}"


def nufile(t):
    obs, cam, kind = t
    url = nuurl(obs, cam, kind)
    p = C / url.split("/")[-1]
    if p.exists():
        return p
    for tr in range(4):
        try:
            with requests.get(url, stream=True, timeout=(25, 160)) as r:
                if r.status_code == 404 and kind.startswith("gti"):
                    return None
                r.raise_for_status()
                f = p.with_suffix(".part")
                with f.open("wb") as fd:
                    for x in r.iter_content(1024 * 1024):
                        fd.write(x)
                with fits.open(f) as h:
                    if kind.startswith("gti"):
                        assert (
                            h[1].name == "STDGTI"
                            and h[1].header["TELESCOP"] == "NuSTAR"
                        )
                    else:
                        assert int(h[1].header["OBS_ID"]) == int(obs)
                f.replace(p)
                if kind.startswith("cl"):
                    print(p.name, p.stat().st_size, flush=True)
                return p
        except Exception as er:
            if tr == 3:
                raise
            time.sleep(tr + 1)


def nu_gti():
    ob = pd.read_csv(ROOT / "roster.csv", dtype={"obsid": str})
    jobs = [
        (o, c, "gti.fits.gz") for o in ob.obsid[ob.cohort == "nustar"] for c in "AB"
    ]
    with ThreadPoolExecutor(4) as ex:
        return list(ex.map(nufile, jobs))


def sample_gti():
    files = nu_gti()
    rows = []
    for o, p in zip([o for o in ids("nustar") for _ in range(2)], files):
        if p is None:
            raise FileNotFoundError(o)
        with fits.open(p) as h:
            b = h[1].header
            assert b["MJDREFI"] == 55197 and not b["TIMEZERO"]
            ts = np.array([h[1].data["START"], h[1].data["STOP"]]).T
            if not ts.size:
                continue
            g = ts + correction(ts.ravel(), b["MJDREFI"] + b["MJDREFF"]).reshape(
                ts.shape
            )
            for n in cycles(g.min(), g.max(), 650):
                a, l = (g - pred(n)).T

                def live(x, y):
                    return np.maximum(0, np.minimum(l, y) - np.maximum(a, x)).sum()

                rows.append(
                    dict(
                        obsid=o,
                        cam=p.name[13],
                        cycle=n,
                        left=live(-650, 0),
                        right=live(0, 650),
                        mid=live(-20, 20),
                    )
                )
    return pd.DataFrame(rows)


def chosen(d):
    return d[(d.mid >= 36) & (d.left >= 180) & (d.right >= 180)].copy()


def nu_download(d):
    jobs = [(o, c, "cl.evt.gz") for o in sorted(chosen(d).obsid.unique()) for c in "AB"]
    with ThreadPoolExecutor(3) as ex:
        return list(ex.map(nufile, jobs))


def nupair(o):
    # Simultaneous good times from the two event lists, excluding
    # zero-length intervals. No class 06 (spacecraft attitude) events.
    source = []
    ranges = []
    names = []
    checks = []
    deadc = []
    obsdates = []
    for c in "AB":
        p = nufile((o, c, "cl.evt.gz"))
        names.append(p.name)
        with p.open("rb") as f:
            checks.append(hashlib.file_digest(f, "sha256").hexdigest())
        with fits.open(p) as h:
            e = h["EVENTS"]
            b = e.header
            assert (
                b["TIMESYS"] == "TT"
                and b["MJDREFI"] == 55197
                and b["TIMEREF"] == "LOCAL"
                and b.get("TIMEZERO", 0) == 0
                and b["TIMEUNIT"] == "s"
            )
            ref = b["MJDREFI"] + b["MJDREFF"]
            obsdates.append(b["DATE-OBS"])
            deadc.append(b["DEADC"])
            g = h["GTI"].data
            ranges.append(np.column_stack([g["START"], g["STOP"]]))
            x, y, scale = position(e)
            d = e.data
            radius = np.hypot(d["X"] - x, d["Y"] - y) * scale
            pi = d["PI"]
            k = (pi >= 35) & (pi < 210) & (radius <= 60)
            source.append((d["TIME"][k].astype(float), radius[k], pi[k]))

    def intersect(a, b):
        i = j = 0
        while i < len(a) and j < len(b):
            l = max(a[i, 0], b[j, 0])
            u = min(a[i, 1], b[j, 1])
            if u > l:
                yield l, u
            if a[i, 1] < b[j, 1]:
                i += 1
            else:
                j += 1

    g = np.array(list(intersect(*ranges)))
    assert np.all(g[1:, 0] >= g[:-1, 1])
    ts = np.linspace(g.min() - 50, g.max() + 50, int((g.max() - g.min()) / 240) + 2)
    co = correction(ts, ref)

    def rel(t):
        return t + np.interp(t, ts, co)

    g = rel(g)
    start, end = g.min(), g.max()
    # Keep fractional live seconds, then an equal-time indicator for events.
    edges = np.arange(np.floor(start), np.ceil(end) + 1)

    def exposure(t):
        i = np.searchsorted(g[:, 0], t, side="right") - 1
        return np.r_[0, np.cumsum(g[:, 1] - g[:, 0])][i + 1] - np.where(
            i < 0, 0, np.maximum(g[i, 1] - t, 0)
        )

    live = np.diff(exposure(edges))
    counts = []
    for t, dr, pi in source:
        t = rel(t)
        i = np.searchsorted(g[:, 0], t, side="right") - 1
        keep = (i >= 0) & (t < g[i, 1])
        src = dr <= 30
        counts.append(
            np.array(
                [
                    np.histogram(t[keep & k], edges)[0]
                    for k in (
                        src,
                        src & (pi >= 85),
                        src & (dr >= 12),
                        dr >= 37.5,
                        dr <= 15,
                    )
                ]
            )
        )
    data = np.vstack(
        [np.rint(live * 1000), counts[0] + counts[1], counts[0][0], counts[1][0]]
    )
    assert data.max() <= 1001 and data.min() >= 0
    row = dict(
        obsid=o,
        inst="FPMA+B",
        file=names,
        utc=obsdates[0],
        start=start,
        end=end,
        frame=0,
        chip=None,
        counts=int(data[1].sum()),
        sha256=checks,
        left=int(edges[0]),
        seconds=round(float(live.sum()), 4),
        deadc=deadc,
    )
    return row, data.astype("uint16")


def buildnu():
    d = sample_gti()
    d.to_csv(
        WORK / "intervals.csv", index=False, float_format="%.4f", lineterminator="\n"
    )
    nu_download(d)
    rows = []
    arrays = {}
    for o in sorted(chosen(d).obsid.unique()):
        r, v = nupair(o)
        r["key"] = "f%03d" % len(rows)
        rows.append(r)
        arrays[r["key"]] = v
        print(o, r["seconds"], r["counts"], flush=True)
    np.savez_compressed(WORK / "nustar.npz", **arrays)
    (WORK / "nustar.json").write_text(
        json.dumps(rows, indent=1, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )


BRIDGE_PN = ["0831801301", "0831801401", "0862470501", "0862470601"]
BRIDGE_NU = ["30602006004", "30602006006"]


def bridge():
    cohort(BRIDGE_PN, "past")
    jobs = [(o, c, "cl.evt.gz") for o in BRIDGE_NU for c in "AB"]
    with ThreadPoolExecutor(2) as ex:
        list(ex.map(nufile, jobs))
    rows = []
    arrays = {}
    for i, o in enumerate(BRIDGE_NU):
        r, v = nupair(o)
        r["key"] = "f%03d" % i
        rows.append(r)
        arrays[r["key"]] = v
    np.savez_compressed(WORK / "pastnu.npz", **arrays)
    (WORK / "pastnu.json").write_text(
        json.dumps(rows, indent=1, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )


def maps():
    """NuSTAR difference stamps, 5 arcsec cells, before and after each fitted edge."""
    from models import sample

    out = {}
    d = sample(["nustar"])
    edges = np.arange(-142.5, 145, 5)
    for o, q in d.groupby("obsid"):
        for cam in "AB":
            path = nufile((o, cam, "cl.evt.gz"))
            with fits.open(path) as h:
                e = h["EVENTS"]
                x, y, scale = position(e)
                b = e.header
                g = h["GTI"].data
                dxy = np.array([e.data["X"] - x, e.data["Y"] - y]) * scale
                pi = e.data["PI"]
                keep = (pi >= 35) & (pi < 210) & (np.max(abs(dxy), axis=0) < 143)
                dx, dy = dxy[:, keep]
                ts = np.linspace(
                    b["TSTART"] - 120,
                    b["TSTOP"] + 120,
                    2 + int((b["TSTOP"] - b["TSTART"]) / 240),
                )
                cor = correction(ts, b["MJDREFI"] + b["MJDREFF"])

                def rel(t):
                    return t + np.interp(t, ts, cor)

                t = rel(e.data["TIME"][keep])
                a, l = rel(g["START"]), rel(g["STOP"])
                for z in q.itertuples():
                    c = pred(z.cycle) + z.lag
                    win = []
                    ex = []
                    for left, right in [(-260, -40), (40, 260)]:
                        exposure = np.maximum(
                            0, np.minimum(l, c + right) - np.maximum(a, c + left)
                        ).sum()
                        assert exposure > 100, (o, z.cycle, exposure)
                        use = (t >= c + left) & (t < c + right)
                        win.append(
                            np.histogram2d(dy[use], dx[use], bins=(edges, edges))[0]
                        )
                        ex.append(exposure)
                    out[str(z.cycle) + cam] = np.array(win, dtype=np.uint16)
                    out[str(z.cycle) + cam + "_time"] = np.round(ex, 4)
        print("maps", o, flush=True)
    np.savez_compressed(WORK / "images.npz", **out)


def pack():
    # All evidence products are staged outside Git. Never overwrite a reference.
    records = {}
    arrays = {}
    for stem in [
        "calibration",
        "discovery",
        "chandra",
        "later",
        "mos",
        "nustar",
        "past",
        "pastnu",
    ]:
        records[stem] = json.loads((WORK / (stem + ".json")).read_text("utf8"))
        with np.load(WORK / (stem + ".npz")) as f:
            arrays.update({stem + "_" + k: f[k] for k in f})
    records["gti_sha256"] = {
        p.name: digest(p)
        for p in sorted(C.glob("nu*01_gti.fits.gz"))
        if p.name[2:13] in ids("nustar")
    }
    np.savez_compressed(WORK / "counts.npz", **arrays)
    (WORK / "products.json").write_text(
        json.dumps(records, indent=1, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )


def digest(p):
    with p.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def compare():
    for fname in ["counts.npz", "images.npz"]:
        with np.load(WORK / fname) as new, np.load(ROOT / fname) as old:
            assert set(new.files) == set(old.files)
            for key in new.files:
                np.testing.assert_array_equal(new[key], old[key], err_msg=key)
    a = json.loads((WORK / "products.json").read_text("utf8"))
    b = json.loads((ROOT / "products.json").read_text("utf8"))
    assert a.keys() == b.keys() and a["gti_sha256"] == b["gti_sha256"]
    for stem in a:
        if stem == "gti_sha256":
            continue
        for z, y in zip(a[stem], b[stem], strict=True):
            assert z.keys() == y.keys()
            for key, val in z.items():
                if isinstance(val, float):
                    assert abs(y[key] - val) < 1.0e-5, (stem, key)
                else:
                    assert y[key] == val, (stem, key)
    pd.testing.assert_frame_equal(
        pd.read_csv(WORK / "intervals.csv"),
        pd.read_csv(ROOT / "intervals.csv"),
        check_exact=True,
    )
    print(
        "Verified exposure metadata, file hashes, interval table and every count/exposure array"
    )


def main():
    import argparse

    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument(
        "--roster",
        action="store_true",
        help="compare the current archive listing to the fixed selection",
    )
    arg.add_argument(
        "--rebuild",
        action="store_true",
        help="download missing public products and compare, using data/cache/",
    )
    args = arg.parse_args()
    if args.roster:
        a = roster().reset_index(drop=True)
        b = pd.read_csv(ROOT / "roster.csv", dtype={"obsid": str})
        pd.testing.assert_frame_equal(a, b, check_dtype=False, atol=0.000001, rtol=0)
        print("Pointing list matches")
    if args.rebuild:
        WORK.mkdir(exist_ok=True, parents=True)
        cohort(TRAIN, "calibration")
        for stem in ["discovery", "chandra", "later"]:
            cohort(ids(stem), stem)
        cohort(ids("discovery") + ids("later"), "mos", ("M1", "M2"))
        buildnu()
        bridge()
        maps()
        pack()
        compare()
    if not (args.roster or args.rebuild):
        arg.print_help()


if __name__ == "__main__":
    main()
