"""Build a compact archive of analyzed cadences and alternate-reduction summaries."""

from pathlib import Path
import csv
import numpy as np
from obtain import fetch, CACHE, DEVEL, LATE, FAST, CONTROLS, Z
from pixels import cut, PIXELS, EXTRA, target, difference
from measure import zero, period, reduce
from ground import read

TP = [6, 30, 33, 39, 93]
DEAD = [60, 79, 80, 67, 88]
FRAME = sorted(DEVEL + LATE + CONTROLS + EXTRA)
ROOT = Path(__file__).resolve().parent


def keep(out, key, t, y):
    # Second differences of integer microseconds compress the barycentric time axis.
    ticks = np.rint(t * 86400.0e6).astype("i8")
    out["t" + key] = np.diff(ticks, 2, prepend=[0, 0])
    out["y" + key] = y.astype("f4")


def unpack(out, s):
    t = out["t" + str(s)].cumsum().cumsum() / 86400.0e6
    return t, out["y" + str(s)].astype(float)


def build():
    from astropy.io import fits

    manifest = []
    out = {}
    for s in FRAME:
        primary = cut if s in EXTRA else fetch
        t, y, z, d = primary(s)
        manifest.append(d)
        if s in EXTRA:
            a = fits.getheader(CACHE / d["file"], 1)
            i, j = a["1CRV5P"] + 4, a["2CRV5P"] + 4
            d["column"], d["row"] = i, j
            assert (s in DEAD) == (i < 45 or i > 2092 or j < 1 or j > 2048)
            if s in DEAD:
                continue
        k = str(s)
        keep(out, k, t, y)
        t, y = unpack(out, s)
        p = period(s)
        t0 = zero(t, y, p)

        def variant(name, t, y):
            ok = np.isfinite(t + y)
            if sum(ok) > 100:
                out[name + k] = reduce(t[ok], y[ok], p, t0)[:, :3]

        variant("wide" if s in EXTRA else "pdc", t, z)
        if s in FAST:
            u, b, _, meta = fetch(s, True)
            variant("fast", u, b)
            manifest.append(meta)
        if s in PIXELS and s not in EXTRA:
            u, b, _, meta = cut(s)
            variant("pixel", u, b)
            if s == 93:
                keep(out, "ffi93", u, b)
            manifest.append(meta)
        if s in TP or s in (63, 65):
            path = target(s) if s in TP else CACHE / f"ffi{s}.fits"
            u, b, image, digest = difference(s, path, t0)
            out["centroid" + k] = image
            if s in TP:
                variant("small", u, b)
                manifest.append(
                    dict(
                        file=path.name,
                        sha256=digest,
                        sector=s,
                        sec=120,
                        used=len(u),
                        total=fits.getheader(path, 1)["NAXIS2"],
                    )
                )
        if s in (15, 93):
            x = fits.getdata(CACHE / d["file"], 1)
            for mask in [32768, 4096, 36864]:
                ok = (
                    ((~mask & x["QUALITY"]) == 0)
                    & np.isfinite(x["TIME"] + x["SAP_FLUX"])
                    & (x["SAP_FLUX_ERR"] > 0)
                )
                out[f"flag{mask}_{s}"] = reduce(
                    x["TIME"][ok].astype(float), x["SAP_FLUX"][ok].astype(float), p, t0
                )
    data, digest = read()
    out["ground"] = data
    manifest.append(dict(file="xfig01.ps", sha256=digest, used=data.shape[1]))
    return out, manifest


def main(write=False):
    out, rows = build()
    dst = ROOT / "cadences.npz"
    src = ROOT / "sources.csv"
    fields = list(dict.fromkeys(k for row in rows for k in row))
    if write:
        np.savez_compressed(dst, **out)
        with src.open("w", newline="") as f:
            w = csv.DictWriter(f, fields, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    with np.load(dst) as a:
        assert set(a.files) == set(out)
        for k, v in out.items():
            np.testing.assert_allclose(a[k], v, rtol=0, atol=1e-7, err_msg=k)
    with src.open(newline="") as f:
        assert list(csv.DictReader(f)) == [
            {k: str(row.get(k, "")) for k in fields} for row in rows
        ]
    print(len(rows), "products", len(out), "arrays", dst.stat().st_size, "bytes")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    main(parser.parse_args().write)
