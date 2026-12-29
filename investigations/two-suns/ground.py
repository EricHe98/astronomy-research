"""Additional ground timings from ZTF DR24."""

from obtain import CACHE
import numpy as np
import csv, io
from orbits import STAR, DAY, ref

POS = {34: (296.435823, 44.641559), 35: (294.496969, 46.689709)}


def objects(n):
    import requests

    a, b = POS[n]
    p = CACHE / f"objects{n}.csv"
    if not p.is_file():
        q = f"select oid, filtercode,ra,dec,ngoodobs,medianmag from ztf_objects_dr24 where contains(point('ICRS',ra,dec),circle('ICRS',{a},{b},0.0006))=1"
        r = requests.get(
            "https://irsa.ipac.caltech.edu/TAP/sync",
            params=dict(QUERY=q, LANG="ADQL", FORMAT="csv", REQUEST="doQuery"),
            timeout=65,
        )
        r.raise_for_status()
        assert b"oid" in r.content
        p.write_bytes(r.content)
    out = sorted(
        csv.DictReader(p.read_text().splitlines()), key=lambda r: int(r["oid"])
    )
    expected = {
        34: [
            766101300005451,
            766201300007461,
            766301300006808,
            1766110400012929,
            1766210400052735,
        ],
        35: [
            766106400002279,
            766206400002995,
            766306400035964,
            1766114300024069,
            1766214300011420,
        ],
    }
    assert [int(v["oid"]) for v in out] == expected[n]
    for r in out:
        assert (
            np.hypot((float(r["ra"]) - a) * np.cos(np.deg2rad(b)), float(r["dec"]) - b)
            * 3600.0
            < 0.5
        )
    return out


def getrow(r):
    import requests

    oid = r["oid"]
    p = CACHE / f"ztf-{oid}.csv"
    if not p.is_file():
        for attempt in range(3):
            try:
                resp = requests.get(
                    "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
                    params=dict(ID=oid, COLLECTION="ztf_dr24", FORMAT="csv"),
                    timeout=45,
                )
                resp.raise_for_status()
                data = list(csv.DictReader(io.StringIO(resp.text)))
                assert len(data) > 10 and all(z["oid"] == oid for z in data)
                p.write_bytes(resp.content)
                break
            except Exception as exc:
                error = exc
                print(oid, str(exc)[:125], flush=True)
        else:
            raise error
    return list(csv.DictReader(p.read_text().splitlines()))


def url(r):
    oid = r["oid"]
    field = int(oid[:-12])
    cc = int(oid[-11:-9])
    qid = int(oid[-9])
    f = r["filtercode"]
    return f"https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/{field//1000}/field{field:06d}/ztf_{field:06d}_{f}_c{cc:02d}_q{qid}_dr24.parquet"


def parquet(r):
    import requests, hashlib
    import pyarrow.parquet as pq

    u = url(r)
    p = CACHE / u.split("/")[-1]
    if not p.exists():
        check = CACHE / "dr24-all.md5"
        if not check.exists():
            z = requests.get(
                "https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/checksum.md5",
                timeout=180,
            )
            z.raise_for_status()
            check.write_bytes(z.content)
        (expected,) = [
            l.split()[0]
            for l in check.read_text().splitlines()
            if l.endswith("/" + p.name)
        ]
        tmp = p.with_suffix(".part")
        with requests.get(u, headers={"Range": "bytes=0-15"}, timeout=75) as z:
            z.raise_for_status()
            size = int(z.headers["Content-Range"].split("/")[-1])
        step = 8 * 1024**2
        with tmp.open("ab") as f:
            while f.tell() < size:
                lo = f.tell()
                hi = min(size - 1, lo + step - 1)
                for attempt in range(3):
                    try:
                        z = requests.get(
                            u, headers={"Range": f"bytes={lo}-{hi}"}, timeout=90
                        )
                        z.raise_for_status()
                        assert (
                            z.status_code == 206
                            and len(z.content) == hi - lo + 1
                            and z.headers["Content-Range"].startswith(f"bytes {lo}-")
                        )
                        f.write(z.content)
                        break
                    except Exception as exc:
                        err = exc
                else:
                    raise err
        with tmp.open("rb") as f:
            assert hashlib.file_digest(f, "md5").hexdigest() == expected
        tmp.replace(p)
    ff = pq.ParquetFile(p)
    ids = ff.read(columns=["objectid"]).column(0).to_numpy()
    (ix,) = np.flatnonzero(ids == int(r["oid"]))
    t = ff.read(columns=["hmjd", "mag", "magerr", "catflags"], use_threads=False)
    return np.array([t[k][int(ix)].as_py() for k in t.column_names]).T


BULK = {"766106400002279", "766206400002995", "1766114300024069", "766301300006808"}


def collect(n):
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation
    from astropy.utils import iers
    import astropy.units as u

    iers.conf.auto_download = False
    loc = EarthLocation.from_geodetic(-116.86 * u.deg, 33.36 * u.deg, 1700 * u.m)
    obj = SkyCoord(*POS[n], unit="deg")
    d = []
    for i, source in enumerate(objects(n)):
        band = "gri".index(source["filtercode"][-1])
        if source["oid"] in BULK:
            for hj, m, err, flags in parquet(source):
                d.append([i, band, np.nan, hj + 2400000.5, 30.0, m, err, flags])
        else:
            for r in getrow(source):
                d.append(
                    [
                        i,
                        band,
                        *[
                            float(r[key])
                            for key in (
                                "mjd",
                                "hjd",
                                "exptime",
                                "mag",
                                "magerr",
                                "catflags",
                            )
                        ],
                    ]
                )
    a = np.array(d)
    # Reconstruct the UTC observation times where the light curve supplies
    # only heliocentric MJD. Check the convention on all dual-stamped rows.
    jd = a[:, 3].copy()
    for _ in range(3):
        t = Time(jd, format="jd", scale="utc", location=loc)
        jd = a[:, 3] - t.light_travel_time(obj, "heliocentric").to_value("day")
    many = np.isfinite(a[:, 2])
    diff = (jd[many] - 2400000.5 - a[many, 2]) * DAY - 0.5 * a[many, 4]
    print(
        "Maximum |HJD vs MJD + half exposure| after correction in s", np.max(abs(diff))
    )
    assert np.max(abs(diff)) < 3.0
    a[:, 2] = jd - 2400000.5
    t = Time(a[:, 2], format="mjd", scale="utc", location=loc)
    assert (
        list(np.bincount(a[:, 0].astype(int)))
        == {34: [1234, 1555, 248, 64, 86], 35: [1236, 1559, 250, 64, 88]}[n]
    )
    return np.column_stack(
        [
            a,
            t.tdb.jd - 2450000 + t.light_travel_time(obj).to_value("day"),
            t.datetime64.astype("datetime64[Y]").astype(int) + 1970,
        ]
    )


def sample(n, Z):
    from orbits import geometry

    a = Z[(Z[:, 7] == 0) & np.isfinite(Z).all(1) & (Z[:, 6] > 0)]
    i, f, _, _, dt, mag, err, _, t, year = a.T
    base = np.array(STAR[n].initial)
    p = np.mean(STAR[n].periods)
    cy = np.rint((t[:, None] - base) / p).astype(int)
    delta = t[:, None] - base - p * cy
    k = np.argmin(abs(delta), axis=1)
    c = cy[np.arange(len(k)), k]
    d = t - base[k] - p * c
    u = d / np.array([geometry(n, j)[1] for j in (0, 1)])[k]
    y = np.empty(len(t))
    e = y.copy()
    for j in np.unique(i):
        m = i == j
        outside = m & (abs(u) > 2)
        med = np.median(mag[outside])
        sig = 1.4826 * np.median(abs(mag[outside] - med))
        y[m] = 10 ** (-0.4 * (mag[m] - med))
        e[m] = np.log(10) * 0.4 * y[m] * np.maximum(err[m], sig)
    m = abs(u) < 1.5
    return np.column_stack([t, year, k, c, d, dt, y, e, f, i, u])[m]


def predictions_z(Z, K, T, P):
    from common import fit, curvature

    t, year, k, c, d, dt, y, e, f, i, u = Z.T
    X, Y, E, g, b = curvature(K, T, P, return_data=True)
    pre = g < 100
    a = fit(X[pre, :-1], Y[pre], E[pre])
    x = (t - d - 5550) / 365.25
    motion = np.array([p[k.astype(int), c.astype(int)] for p in P[1:]])
    F = np.column_stack([1 - k, k, x, motion[1] - motion[0], x * x])
    return np.column_stack([motion[0] + F[:, :-1] @ a, motion[0] + F @ b])


def fitground(n, Z, pred, shape="kep", offset=0.0, duration=1.0):
    from eclipses import profile
    from scipy.optimize import minimize_scalar, brentq

    t, year, k, c, d, dt, y, e, f, i, u = Z.T
    m0 = pred[:, 0]
    change = pred[:, 1] - m0
    label = (k * 3 + f).astype(int)

    def score(shift):
        prof = np.zeros(len(d))
        for j in (0, 1):
            use = k == j
            _, model = profile(n, j, shape)
            prof[use] = model(
                (d[use] + (offset - shift[use]) / DAY) / duration,
                dt[use] / (DAY * duration),
            )
        w = 1 / e**2
        for _ in range(16):
            top = np.bincount(label, weights=w * (1 - y) * prof, minlength=6)
            bot = np.bincount(label, weights=w * prof**2, minlength=6)
            dep = np.maximum(0, top / np.maximum(bot, 1.0e-9))
            r = (y - 1 + prof * dep[label]) / e
            w = 1 / e**2 / np.sqrt(1 + (r / 2.5) ** 2)
        return np.sum(12.5 * (np.sqrt(1 + (r / 2.5) ** 2) - 1))

    def best(scale, lim):
        fun = lambda s: score(m0 + scale * s)
        sol = minimize_scalar(fun, bounds=(-lim, lim), method="bounded")
        a = sol.x

        # Avoid measuring the curvature of a discrete profile interpolation knot.
        def side(sign):
            f = lambda v: fun(a + sign * v) - sol.fun - 1
            return brentq(f, 0, 2 * lim) if f(2 * lim) > 0 else np.inf

        stat = max(side(1), side(-1))
        return a, stat, sol.fun

    return np.r_[
        len(t), score(m0), score(m0 + change), best(change, 6.0), best(1.0, 1400.0)
    ]


def ground(n, Z, pred):
    base = fitground(n, Z, pred)
    rows = []
    for j in np.unique(Z[:, 1]):
        take = Z[:, 1] != j
        rows.append(fitground(n, Z[take], pred[take]))
    jk = np.zeros_like(base)
    jk[[3, 6]] = np.std(np.asarray(rows)[:, [3, 6]], axis=0) * np.sqrt(len(rows) - 1)
    return base, jk, np.array(rows)


def planet_z(Z, K, P):
    from compare import Data, forecast

    b = Data(
        Z[:, 2].astype(int),
        Z[:, 3].astype(int),
        Z[:, 0] - Z[:, 4],
        np.zeros(len(Z)),
        np.ones(len(Z)),
        Z[:, 1],
    )
    return np.column_stack([forecast(K, m)(b) for m in P[1:]])
