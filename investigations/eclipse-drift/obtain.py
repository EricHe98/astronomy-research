from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests, numpy as np
from astropy.io import fits

CACHE = Path(__file__).resolve().parents[2] / "data/cache/eclipse-drift"
TIC = dict(AA=425064757, GK=1002601703, DE=446175401, RR=219244444)
OBS = {
    3: ("2018263035959", 123),
    4: ("2018292075959", 124),
    5: ("2018319095959", 125),
    16: ("2019253231442", 152),
    22: ("2020049080258", 174),
    23: ("2020078014623", 177),
    30: ("2020266004630", 195),
    32: ("2020324010417", 200),
    49: ("2022057073128", 221),
    50: ("2022085151738", 222),
    76: ("2024058030222", 271),
    97: ("2025258001959", 294),
}
BENCH = ["AA3", "AA5", "GK50"]
TRAIN = [
    "DE16",
    "DE22",
    "DE23",
    "DE49",
    "DE49f",
    "RR3",
    "RR4",
    "RR5",
    "RR30",
    "RR30f",
    "RR32",
    "RR32f",
]
TEST = ["DE76", "RR97", "RR97q", "RR98q"]


def uri(key):
    tic = TIC[key[:2]]
    sec = int(key[2:].rstrip("fq"))
    if key.endswith("q"):
        return f"mast:HLSP/qlp/s{sec:04d}/0000/0002/1924/4444/hlsp_qlp_tess_ffi_s{sec:04d}-{tic:016d}_tess_v01_llc.fits"
    stamp, p = OBS[sec]
    suffix = "a_fast-lc" if key.endswith("f") else "s_lc"
    return f"mast:TESS/product/tess{stamp}-s{sec:04d}-{tic:016d}-{p:04d}-{suffix}.fits"


def get(key):
    url = uri(key)
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / url.split("/")[-1]
    if not path.exists():
        r = requests.get(
            "https://mast.stsci.edu/api/v0.1/Download/file/",
            params={"uri": url},
            timeout=100,
        )
        r.raise_for_status()
        if not r.content.startswith(b"SIMPLE "):
            raise ValueError((key, r.text[:120]))
        with fits.open(__import__("io").BytesIO(r.content)) as h:
            assert len(h[1].data) > 100 and h[0].header["TICID"] == TIC[key[:2]]
        path.write_bytes(r.content)
    return path


def read(key):
    with fits.open(get(key)) as h:
        header = h[1].header
        d = h[1].data
        assert h[0].header["TICID"] == TIC[key[:2]] and h[0].header["SECTOR"] == int(
            key[2:].rstrip("qf")
        )
        if key.endswith("q"):
            assert (
                header["TIMESYS"] == "TDB"
                and header["BJDREFI"] == 2457000
                and abs(86400 * header["TIMEDEL"] - 200) < 1.0e-6
            )

            # No SAP errors. S97 also lacks finite detrended errors. Use robust
            # adjacent-difference noise for both series and sectors.
            def noise(z):
                v = z[d["QUALITY"] == 0]
                return np.full(
                    len(z), 1.4826 * np.nanmedian(np.abs(np.diff(v))) / np.sqrt(2)
                )

            return np.array(
                [
                    d["TIME"],
                    d["SAP_FLUX"],
                    noise(d["SAP_FLUX"]),
                    d["DET_FLUX"],
                    noise(d["DET_FLUX"]),
                    d["QUALITY"],
                ],
                float,
            )
        assert (
            header["TIMESYS"] == "TDB"
            and header["BJDREFI"] == 2457000
            and header["BJDREFF"] == 0
            and header["TIMEPIXR"] == 0.5
        )
        assert (
            abs(86400 * header["TIMEDEL"] - (20 if key.endswith("f") else 120)) < 1.0e-5
        )
        a = np.array(
            [
                d[k]
                for k in [
                    "TIME",
                    "SAP_FLUX",
                    "SAP_FLUX_ERR",
                    "PDCSAP_FLUX",
                    "PDCSAP_FLUX_ERR",
                    "QUALITY",
                ]
            ],
            float,
        )
    return a


def normalizations(a):
    for j in [1, 3]:
        valid = (a[5] == 0) & np.isfinite(a[0] + a[j] + a[j + 1]) & (a[j + 1] > 0)
        yield float(np.median(a[j, valid]))


def normalized(key):
    from timing import normalize

    a = read(key)
    return normalize(a, list(normalizations(a)))


def compress(key):
    from timing import DAY, start
    import hashlib

    a = read(key)
    if key in BENCH:
        use = np.ones(len(a[0]), bool)
    else:
        (t0, p), _ = start(key)
        epoch = np.rint((a[0] - t0) / p)
        use = (np.abs((a[0] - t0 - p * epoch) * DAY) <= 3860) & (a[5] == 0)
        if not key.endswith(("q", "f")):
            # Equal exposure count, offset quarter-orbit for retrospective injections.
            off = a[0] - t0 - p * 0.25
            use |= (np.abs((off - p * np.rint(off / p)) * DAY) <= 3200) & (a[5] == 0)
    tag = hashlib.sha256(np.ascontiguousarray(a, dtype="<f8").tobytes()).hexdigest()
    print(key, a.shape[1], use.sum())
    return (
        a[0, use],
        a[1:, use].astype(np.float32),
        np.array(list(normalizations(a))),
        [key, uri(key), a.shape[1], int((a[5] == 0).sum()), int(use.sum()), tag],
    )


if __name__ == "__main__":
    import csv

    root = Path(__file__).resolve().parent
    evidence = {}
    with (root / "products.csv").open("w", encoding="utf8", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(["name", "MAST_URI", "rows", "quality0", "saved", "science_sha256"])
        for k in BENCH + TRAIN + TEST:
            evidence[k], evidence[k + "_flux"], evidence[k + "_median"], row = compress(
                k
            )
            w.writerow(row)
    np.savez_compressed(root / "photometry.npz", **evidence)
