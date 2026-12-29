"""Archive access only. Nothing here contacts MAST at import time."""

import csv
from pathlib import Path
import io, time, requests
from astropy.io import fits
import numpy as np

C = Path(__file__).resolve().parents[2] / "data/cache/ura"


def get(name, start, end):
    for attempt in range(5):
        try:
            r = requests.get(
                "https://mast.stsci.edu/api/v0.1/Download/file/",
                params={"uri": "mast:JWST/product/" + name},
                headers={
                    "Range": f"bytes={start}-{end}",
                    "Accept-Encoding": "identity",
                },
                timeout=(15, 65),
                stream=True,
            )
            with r:
                assert r.status_code == 206 and r.headers.get(
                    "Content-Range", ""
                ).startswith(f"bytes {start}-{end}/"), (
                    r.status_code,
                    r.headers.get("Content-Range"),
                )
                assert len(r.content) == end - start + 1
                return r.content
        except (AssertionError, requests.RequestException) as e:
            if attempt == 4:
                raise
            time.sleep(1 + attempt * 2)


def hdr(name, start=0, count=22):
    s = io.BytesIO(get(name, start, start + 2880 * count - 1))
    h = fits.Header.fromfile(s)
    return h, start + s.tell()


from astropy.wcs import WCS
from concurrent.futures import ThreadPoolExecutor

roots = [
    f"jw{p:05d}001001_0210{part}_{j:05d}_nrcb1"
    for p, part, num in [(6379, 1, 5), (6379, 3, 5), (9482, 1, 6)]
    for j in range(1, num + 1)
]


def next_ext(h, st):
    n = int(np.prod([h["NAXIS" + str(j + 1)] for j in range(h["NAXIS"])]))
    return st + 2880 * ((n * (abs(h["BITPIX"]) // 8) + 2879) // 2880)


def frames(root):
    f = C / (root + ".npz")
    if f.exists():
        return
    n = root + "_rateints.fits"
    cal = root + "_cal.fits"
    ph, s = hdr(cal)
    sc, s = hdr(cal, s)
    assert ph["FILTER"] == "F150W2" and ph["DETECTOR"] == "NRCB1"
    w = WCS(sc, fix=False)
    xy = np.array(w.all_world2pix(sc["MT_RA"], sc["MT_DEC"], 0))
    x, y = np.rint(xy).astype(int)
    half = 224
    p, s = hdr(n)
    h, ss = hdr(n, s, 5)
    e, es = hdr(n, next_ext(h, ss), 4)
    q, qs = hdr(n, next_ext(e, es), 4)
    t, ts = hdr(n, next_ext(q, qs), 4)
    assert h["EXTNAME"] == "SCI" and q["EXTNAME"] == "DQ" and q["BZERO"] == 2**31
    assert h["NAXIS1"] == h["NAXIS2"] == 2048 and h["NAXIS3"] == 10
    assert min(x, y, 2048 - x, 2048 - y) > half, (root, x, y)
    assert t["EXTNAME"] == "INT_TIMES" and t["NAXIS1"] == 52 and t["NAXIS2"] == 10
    times = np.frombuffer(
        get(n, ts, ts + 519), dtype=[("index", ">i4"), ("t", ">f8", (6,))]
    )
    assert np.array_equal(times["index"], np.arange(1, 11))

    def strip(k, j):
        pos = k + 4 * 2048 * (2048 * j + y - half)
        z = get(n, pos, pos + 4 * 2048 * 2 * half - 1)
        cut = (
            np.frombuffer(z, ">f4" if k == ss else ">u4")
            .reshape(2 * half, 2048)[:, x - half : x + half]
            .copy()
        )
        return cut.astype("f4") if k == ss else np.bitwise_xor(cut, np.uint32(2**31))

    arr = []
    dq = []
    for j in range(10):
        binfile = C / (root + f"-{j}.npz")
        if not binfile.exists():
            np.savez_compressed(binfile, s=strip(ss, j), q=strip(qs, j))
        with np.load(binfile) as d:
            arr.append(d["s"])
            dq.append(d["q"])
    np.savez_compressed(
        f,
        s=np.stack(arr),
        q=np.stack(dq),
        ctr=xy,
        org=[x - half, y - half],
        t=times["t"].astype(float)[:, :3],
        cal=sc.tostring(),
        p=ph.tostring(),
    )
    print("saved", root, xy, flush=True)


def fetch():
    C.mkdir(parents=True, exist_ok=True)

    def task(root):
        try:
            frames(root)
        except Exception as ex:
            print("failed", root, repr(ex), flush=True)
            return False
        return True

    with ThreadPoolExecutor(4) as pool:
        assert all(list(pool.map(task, roots)))


def headers(root):
    f = C / (root + ".head")
    if not f.exists():
        stream = io.BytesIO(get(root + "_cal.fits", 0, 2880 * 40 - 1))
        ph = fits.Header.fromfile(stream)
        sc = fits.Header.fromfile(stream)
        assert sc["EXTNAME"] == "SCI"
        f.write_bytes(stream.getvalue()[: stream.tell()])
    with f.open("rb") as s:
        ph = fits.Header.fromfile(s)
        sc = fits.Header.fromfile(s)
    return ph, sc


def where(root):
    ph, sc = headers(root)
    w = WCS(sc, fix=False)
    xy = np.array(w.all_world2pix(sc["MT_RA"], sc["MT_DEC"], 0, quiet=True))
    return xy, ph, sc


def manifest():
    with Path(__file__).with_name("products.csv").open(encoding="utf8") as h:
        return [row["product"] for row in csv.DictReader(h) if row["use"] != "training"]


def infield(r):
    xy, ph, sc = where(r)
    return np.min(np.r_[xy, [sc["NAXIS1"], sc["NAXIS2"]] - xy]) > -160


def fields():
    return [
        s
        for s in manifest()
        if s.startswith("jw0897500") and int(s[7:10]) >= 5 and infield(s)
    ]


def bbox(xy, n):
    x, y = np.rint(xy).astype(int)
    return (max(0, x - 172), max(0, y - 172), min(n, x + 172), min(n, y + 172))


def chunk(root):
    xy, h, sc = where(root)
    n = root + "_uncal.fits"
    ph, t = hdr(n)
    s, q = hdr(n, t, 4)
    side = s["NAXIS1"]
    nread = s["NAXIS3"]
    assert (
        nread in (90, 900)
        and ph["READPATT"] == "RAPID"
        and ph["NFRAMES"] == 1
        and ph["GROUPGAP"] == 0
    )
    assert (
        s["BITPIX"] == 16
        and s["BZERO"] == 32768
        and s["NAXIS2"] == side
        and s["NAXIS4"] == 1
    )
    x, y, X, Y = bbox(xy, side)
    for j in range(10):
        f = C / (root + f"-raw{j}.npy")
        if f.exists():
            continue
        rows = nread // 10
        idx = q + 2 * side * side * j * rows
        if side == 320:
            r = get(n, idx, idx + 2 * side * side * rows - 1)
            a = np.frombuffer(r, ">i2").reshape(rows, side, side)[:, y:Y, x:X]
        else:

            def read(i):
                u = idx + 2 * side * (side * i + y)
                return np.frombuffer(
                    get(n, u, u + 2 * side * (Y - y) - 1), ">i2"
                ).reshape(Y - y, side)[:, x:X]

            a = np.array([read(i) for i in range(rows)])
        np.save(f, (a.astype("i4") + 32768).astype("u2"))
        if j in [0, 4, 9]:
            print(root, "chunk", j, flush=True)
    rate = C / (root + "-slope.npz")
    if not rate.exists():
        name = root + "_rateints.fits"
        p, t = hdr(name)
        im, j = hdr(name, t, 5)
        start = j + y * side * 4
        z = np.frombuffer(
            get(name, start, start + 4 * side * (Y - y) - 1), ">f4"
        ).reshape(Y - y, side)[:, x:X]
        np.savez_compressed(rate, v=z)


def take(s):
    try:
        chunk(s)
        return True
    except Exception as e:
        print("error", s, repr(e)[:200], flush=True)
        return False


def raw():
    with ThreadPoolExecutor(5) as pool:
        assert all(list(pool.map(take, fields())))


def aux():
    return [s for s in manifest() if not s.startswith("jw08975") or int(s[7:10]) < 5]


def older(root):
    f = C / (root + "-short.npz")
    if f.exists():
        return
    xy, ph, sc = where(root)
    n = root + "_rateints.fits"
    p, s = hdr(n)
    h, ss = hdr(n, s, 5)
    e, es = hdr(n, next_ext(h, ss), 4)
    q, qs = hdr(n, next_ext(e, es), 4)
    t, ts = hdr(n, next_ext(q, qs), 4)
    assert h["EXTNAME"] == "SCI" and q["EXTNAME"] == "DQ" and q["BZERO"] == 2**31
    side = h["NAXIS1"]
    nt = h["NAXIS3"]
    assert h["NAXIS2"] == side and nt == ph["NINTS"]
    assert t["EXTNAME"] == "INT_TIMES" and t["NAXIS1"] == 52 and t["NAXIS2"] == nt
    times = np.frombuffer(
        get(n, ts, ts + 52 * nt - 1), dtype=[("index", ">i4"), ("t", ">f8", (6,))]
    )
    assert np.array_equal(times["index"], np.arange(1, nt + 1))
    x, y, X, Y = bbox(xy, side)

    def strip(k, j):
        pos = k + 4 * side * (side * j + y)
        z = get(n, pos, pos + 4 * side * (Y - y) - 1)
        cut = (
            np.frombuffer(z, ">f4" if k == ss else ">u4")
            .reshape(Y - y, side)[:, x:X]
            .copy()
        )
        return cut.astype("f4") if k == ss else np.bitwise_xor(cut, np.uint32(2**31))

    arr = np.stack([strip(ss, j) for j in range(nt)])
    dq = np.stack([strip(qs, j) for j in range(nt)])
    np.savez_compressed(
        f,
        s=arr,
        q=dq,
        ctr=xy,
        org=[x, y],
        t=times["t"].astype(float)[:, 1],
        cal=sc.tostring(),
        p=ph.tostring(),
    )
    print(root, "saved", arr.shape, flush=True)


def maybe(r):
    try:
        if infield(r):
            older(r)
        return True
    except Exception as e:
        print("error", r, repr(e)[:170], flush=True)
        return False


def fetch_earlier():
    with ThreadPoolExecutor(3) as pool:
        assert all(list(pool.map(maybe, aux())))


if __name__ == "__main__":
    fetch()
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(headers, manifest()))
    raw()
    fetch_earlier()
