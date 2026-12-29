"""Public photometry retrieval and time-system checks."""

import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

C = Path("../../data/cache/koi")
KIC = 8112039
TIC = 272489043
NEIGHBOR = 272489100  # Gaia 2078829459073922304, 76.06 arcsec away
KEPLER = [
    "2009131105131",
    "2009166043257",
    "2009259160929",
    "2009350155506",
    "2010078095331",
    "2010174085026",
    "2010265121752",
    "2010355172524",
    "2011073133259",
    "2011177032512",
    "2011271113734",
    "2012004120508",
    "2012088054726",
    "2012179063303",
    "2012277125453",
    "2013011073258",
    "2013098041711",
    "2013131215648",
]
TESS = {
    14: "2019198215352-0150",
    15: "2019226182529-0151",
    41: "2021204101404-0212",
    54: "2022190063128-0227",
    55: "2022217014003-0242",
    74: "2024003055635-0269",
    75: "2024030031500-0270",
    81: "2024196212429-0276",
    82: "2024223182411-0278",
}


def uri(key):
    kind, s = key[0], int(key[1:])
    if kind == "K":
        return f"mast:Kepler/url/missions/kepler/lightcurves/0081/{KIC:09d}/kplr{KIC:09d}-{KEPLER[s]}_llc.fits"
    if kind == "S":
        a, b = TESS[s].split("-")
        return f"mast:TESS/product/tess{a}-s{s:04d}-{TIC:016d}-{b}-s_lc.fits"
    if kind == "T":
        return f"mast:HLSP/tess-spoc/s{s:04d}/target/0000/0002/7248/9043/hlsp_tess-spoc_tess_phot_{TIC:016d}-s{s:04d}_tess_v1_lc.fits"
    if kind in ("Q", "N"):
        tic = NEIGHBOR if kind == "N" else TIC
        version = 2 if s in (74, 75) else 1
        return f"mast:HLSP/qlp/s{s:04d}/0000/0002/7248/{tic % 10000:04d}/hlsp_qlp_tess_ffi_s{s:04d}-{tic:016d}_tess_v0{version}_llc.fits"
    raise KeyError(key)


def retrieve(key):
    import io

    import requests
    from astropy.io import fits

    u = uri(key)
    C.mkdir(exist_ok=True, parents=True)
    path = C / u.split("/")[-1]
    if path.exists():
        return path
    for i in range(4):
        try:
            res = requests.get(
                "https://mast.stsci.edu/api/v0.1/Download/file/",
                params={"uri": u},
                timeout=(10, 60),
            )
            if res.status_code == 404:
                print("missing", key, u, flush=True)
                return
            res.raise_for_status()
            with fits.open(io.BytesIO(res.content)) as h:
                assert h[1].header["NAXIS2"] == len(h[1].data) > 0
                print(
                    key,
                    len(h[1].data),
                    h[0].header.get("KEPLERID", h[0].header.get("TICID")),
                    h[1].header.get("TIMESYS"),
                    h[1].header.get("BJDREFI"),
                    h[1].header.get("TIMEDEL"),
                    flush=True,
                )
            path.write_bytes(res.content)
            return path
        except (OSError, ValueError) as e:
            if i == 3:
                raise
            print(key, str(e)[:60], flush=True)
            time.sleep(1 + 2 * i)


def fetch(keys):
    with ThreadPoolExecutor(4) as pool:
        return list(pool.map(retrieve, keys))


def series(key):
    import hashlib

    from astropy.io import fits

    path = C / uri(key).split("/")[-1]
    kind, s = key[0], int(key[1:])
    with fits.open(path) as h:
        main = h[0].header
        cols = h[1].data
        hdr = h[1].header
        k = kind == "K"
        assert (
            (main["KEPLERID"] == KIC and main["QUARTER"] == s)
            if k
            else (main["TICID"] == (NEIGHBOR if kind == "N" else TIC) and main["SECTOR"] == s)
        )
        if k:
            # Same seasonal attitude every four quarters, including Q0/Q1.
            expected = (59, 67, 27, 19)[s % 4] if s else 67
            assert main["CHANNEL"] == expected
        assert (
            hdr["TIMESYS"] == "TDB"
            and hdr["TIMEREF"] == "SOLARSYSTEM"
            and hdr.get("BJDREFF", 0) == 0
        )
        ref = hdr["BJDREFI"]
        assert ref == (2454833 if k else 2457000)
        x, y, z, q = [
            cols[name].astype(float)
            for name in (
                "TIME",
                ("KSPSAP_FLUX" if "KSPSAP_FLUX" in cols.names else "DET_FLUX")
                if kind in ("Q", "N")
                else "PDCSAP_FLUX",
                "SAP_FLUX",
                "SAP_QUALITY" if k else "QUALITY",
            )
        ]
        digest = hashlib.sha256()
        for a in [x, y, z, q]:
            a[np.isnan(a)] = np.nan
            digest.update(a.astype("<f8").tobytes())
        ok = np.isfinite(x + y + z) & (q == 0) & (y > 0) & (z > 0)
        dt = hdr["TIMEDEL"]
        assert abs(np.median(np.diff(x[ok])) / dt - 1) < 0.002
        row = [
            key,
            path.name,
            digest.hexdigest(),
            ref,
            dt,
            len(x),
            ok.sum(),
            hdr.get("CROWDSAP", ""),
            main.get("CAMERA", ""),
            main.get("CCD", ""),
        ]
        from measure import T0

        def norm(a):
            return np.rint(1e8 * (a[ok] / np.median(a[ok]) - 1)).astype(np.int32)

        t = np.rint((x[ok] + (ref - T0)) * 86400000).astype(np.int64)
        assert np.all(np.diff(t) > 0)
        return np.column_stack(
            [
                t / 86400000,
                norm(y) / 100,
                norm(z) / 100,
                np.full(len(t), dt),
                np.full(len(t), s),
            ]
        ), row


def responses():
    import io

    import requests
    from astropy.io.votable import parse_single_table

    curves = {}
    for name, fid in [("Kepler", "Kepler/Kepler.K"), ("TESS", "TESS/TESS.Red")]:
        f = C / f"{name}.xml"
        if not f.exists():
            r = requests.get(
                "https://svo2.cab.inta-csic.es/theory/fps/fps.php",
                params={"ID": fid},
                timeout=(10, 40),
            )
            r.raise_for_status()
            a = parse_single_table(io.BytesIO(r.content))
            f.write_bytes(r.content)
        else:
            a = parse_single_table(str(f))
        table = a.to_table()
        curves[name] = np.stack(
            [
                np.asarray(table["Wavelength"], float) / 10,
                np.asarray(table["Transmission"], float),
            ]
        )
    return curves


TSETS = [[14, 15], [41], [54, 55], [74, 75], [81, 82]]
QSETS = TSETS
ALL = (
    [f"K{i}" for i in range(18)]
    + [f"T{s}" for s in TESS]
    + ["S14", "S15"]
    + [f"{tag}{s}" for tag in ("Q", "N") for sect in QSETS for s in sect]
)


def pack(dest):
    import csv

    records = []
    out = responses()
    for key in ALL:
        d, row = series(key)
        t = np.rint(d[:, 0] * 86400000).astype(np.int64)
        z = np.stack(
            [np.diff(t, prepend=t[0]), np.rint(d[:, 1] * 100), np.rint(d[:, 2] * 100)]
        )
        assert abs(z).max() < 2**31
        out[key] = z.astype(np.int32)
        records.append(row + [t[0]])
    np.savez_compressed(dest / "curves.npz", **out)
    with (dest / "products.csv").open("w", encoding="utf8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "id",
                "filename",
                "sha_time_flux_alt_flags",
                "reference",
                "cadence_d",
                "total",
                "kept",
                "crowdsap",
                "camera",
                "ccd",
                "t0_ms",
            ]
        )
        w.writerows(records)


def load():
    import csv

    with open("products.csv", newline="") as f:
        meta = {v["id"]: v for v in csv.DictReader(f)}
    data = {}
    with np.load("curves.npz") as z:
        assert set(meta) == set(ALL) and set(z) == set(ALL) | {"Kepler", "TESS"}
        for k in ALL:
            m = meta[k]
            dt, y, alt = z[k].astype(np.int64)
            t = (np.cumsum(dt) + int(m["t0_ms"])) / 86400000.0
            assert (
                len(t) == int(m["kept"])
                and np.all(np.diff(t) > 0)
                and m["filename"] == uri(k).split("/")[-1]
            )
            data[k] = np.column_stack(
                [
                    t,
                    y / 100.0,
                    alt / 100.0,
                    np.full(len(t), float(m["cadence_d"])),
                    np.full(len(t), int(k[1:])),
                ]
            )
    return data


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    files = fetch(ALL)
    assert all(files)
    if args.write:
        pack(Path("."))
    else:
        pack(C)
        assert (C / "products.csv").read_text() == Path("products.csv").read_text()
        with np.load(C / "curves.npz") as a, np.load("curves.npz") as b:
            for k in a.files:
                np.testing.assert_array_equal(a[k], b[k])
        print("Verified science digests and retained series.")
