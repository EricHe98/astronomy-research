"""The public SPOC two-minute stream. Fetch the holdout only on explicit request."""

import csv
import hashlib
import io
from pathlib import Path

import numpy as np

ROOT = Path("../../data/cache")
HD, SIG = 11400909, 11286209
NAMES = {
    6: "2018349182500-0126",
    32: "2020324010417-0200",
    98: "2025312202959-0298",
    110: "2026304202459-0312",
}
EARLY = ["B6", "B32", "H6", "H98"]
ALL = EARLY + ["H110"]


def path(key, kind):
    s = int(key[1:])
    tic = SIG if key[0] == "B" else HD
    stamp, ver = NAMES[s].split("-")
    t = f"{tic:016d}"
    name = f"tess{stamp}-s{s:04d}-{t}-{ver}-s_{kind}.fits"
    return (
        f"tess/public/tid/s{s:04d}/"
        + "/".join(t[i : i + 4] for i in range(0, 16, 4))
        + "/"
        + name
    )


def fetch(key, kind):
    import requests
    from astropy.io import fits

    uri = path(key, kind)
    f = ROOT / uri.split("/")[-1]
    if f.exists():
        return f
    ROOT.mkdir(parents=True, exist_ok=True)
    for url in [
        "https://stpubdata.s3.amazonaws.com/" + uri,
        "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
        + f.name,
    ]:
        try:
            r = requests.get(url, timeout=(20, 180))
            r.raise_for_status()
            with fits.open(io.BytesIO(r.content)) as h:
                assert len(h[1].data["TIME"]) > 5000 and h[0].header["SECTOR"] == int(
                    key[1:]
                )
            f.write_bytes(r.content)
            return f
        except (OSError, ValueError) as exc:
            print(str(exc)[:120])
    raise OSError(f"could not retrieve {uri}")


def stamp(*arrays):
    sha = hashlib.sha256()
    for a in arrays:
        b = np.array(a, dtype="<f4")
        if a.dtype.itemsize > 4:
            b = a.astype("<f8")
        b[np.isnan(b)] = np.nan
        sha.update(b.tobytes())
    return sha.hexdigest()


def arrays(key, kind):
    from astropy.io import fits
    from scipy.ndimage import binary_dilation

    f = fetch(key, kind)
    with fits.open(f) as h:
        meta, tbl = h[0].header, h[1]
        assert meta["TICID"] == (HD if key[0] == "H" else SIG) and meta[
            "SECTOR"
        ] == int(key[1:])
        assert tbl.header["TIMESYS"] == "TDB" and tbl.header["BJDREFI"] == 2457000
        assert (
            tbl.header.get("BJDREFF", 0) == 0
            and abs(tbl.header["TIMEDEL"] * 86400 - 120) < 0.01
        )
        d = tbl.data
        t = d["TIME"].astype(float)
        q = d["QUALITY"]
        good = (q == 0) & np.isfinite(t)
        apt = wide = 0
        if kind == "tp":
            a = h[2].data
            mask = (a & 2) > 0
            larger = binary_dilation(mask) & ((a & 1) > 0)
            apt, wide = mask.sum(), larger.sum()
            assert wide >= apt > 2
            pix = d["FLUX"]
            sha = stamp(d["TIME"], q, pix, a)
            primary = pix[:, mask].sum(1, dtype=float)
            extra = pix[:, larger].sum(1, dtype=float)
        else:
            primary = d["SAP_FLUX"].astype(float)
            extra = d["PDCSAP_FLUX"].astype(float)
            sha = stamp(d["TIME"], q, d["SAP_FLUX"], d["PDCSAP_FLUX"])
        good &= np.isfinite(primary) & (primary > 0)
        ledger = dict(
            id=key,
            product=f.name,
            digest=sha,
            total=len(t),
            n_good=int(good.sum()),
            camera=meta["CAMERA"],
            ccd=meta["CCD"],
            aperture=apt,
            expanded=wide,
        )
        return ledger, np.stack((t[good], primary[good], extra[good]))


def extract(key):
    records = []
    if key[0] == "H":
        record, (t, y, wide) = arrays(key, "tp")
        records.append(record)
        pdc = np.full_like(t, np.nan)
        if key != "H110":
            rec, (u, sap, corr) = arrays(key, "lc")
            records.append(rec)
            _, i, j = np.intersect1d(t, u, return_indices=True)
            assert len(i) > 0.95 * len(t)
            assert np.nanmedian(abs(y[i] / sap[j] - 1)) < 1e-6
            pdc[i] = corr[j]
    else:
        rec, (t, y, pdc) = arrays(key, "lc")
        records.append(rec)
        wide = y.copy()
    assert np.all(np.diff(t) > 0)

    # 0.01 s, 0.1 ppm. Preserve missing alternate measurements.
    def ppm(v):
        keep = np.isfinite(v) & (v > 0)
        z = np.full(len(v), -(2**31), dtype=np.int32)
        if keep.any():
            b = np.rint((v[keep] / np.median(v[keep]) - 1) * 1e7)
            assert abs(b).max() < 2**31 - 1
            z[keep] = b.astype(np.int32)
        return z

    dt = np.rint(t * 8640000).astype(np.int64)
    for row in records:
        row["start_cs"] = dt[0]
    delta = np.diff(dt, prepend=dt[0])
    assert delta.max() < 2**31
    return records, np.stack((delta.astype(np.int32), ppm(y), ppm(wide), ppm(pdc)))


def build(keys, dest):
    log = []
    items = {}
    for key in keys:
        lines, stream = extract(key)
        log.extend(lines)
        items[key] = stream
    with (dest / "products.csv").open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=list(log[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(log)
    np.savez_compressed(dest / "series.npz", **items)


def load(keys=ALL, base=Path(".")):
    out = {}
    with (base / "products.csv").open() as f:
        meta = list(csv.DictReader(f))
    with np.load(base / "series.npz") as z:
        for k in keys:
            row = next(m for m in meta if m["id"] == k)
            dt, *v = z[k]
            t = (np.cumsum(dt, dtype=np.int64) + int(row["start_cs"])) / 8640000.0
            assert np.all(np.diff(t) > 0) and len(t) == int(row["n_good"])
            out[k] = np.column_stack(
                (t, *[np.where(a == -(2**31), np.nan, a / 10.0) for a in v])
            )
    return out


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--early", action="store_true")
    args = parser.parse_args()
    keys = EARLY if args.early else ALL
    ROOT.mkdir(parents=True, exist_ok=True)
    build(keys, Path(".") if args.write else ROOT)
    if not args.write:
        assert Path("products.csv").read_text() == (ROOT / "products.csv").read_text()
        a, b = load(keys), load(keys, ROOT)
        for key in keys:
            np.testing.assert_array_equal(a[key], b[key])
        print("Public science arrays match.")
