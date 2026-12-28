"""Fetch the archived inputs in archive.csv from MAST and ESO. Run from this directory."""

import csv
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from astropy.io import fits

C = Path("../../data/cache")


def ids(y, step=3):
    p, visits = {
        2010: ("obiw", [35, 36, 38]),
        2011: ("obiw", [31, 32, 34]),
        2017: ("odlv", [1, 3, 5]),
        2019: ("oe3m", [1, 2, 4]),
        2020: ("oebg", [1, 2, 4]),
        2021: ("oenf", [1, 2, 3]),
    }[y]
    return [f"{p}{v:02}0{step}0" for v in visits]


def fetch(i):
    import requests

    name = i + "_crj.fits"
    out = C / name
    if not out.exists():
        for j in range(3):
            try:
                r = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file",
                    params={"uri": "mast:HST/product/" + name},
                    timeout=65,
                )
                r.raise_for_status()
                if not r.content.startswith(b"SIMPLE"):
                    raise ValueError(r.content[:128])
                with fits.HDUList.fromstring(r.content) as hd:
                    assert (
                        hd[0].header["ROOTNAME"].lower() == i
                        and hd["SCI"].data.size > 0
                    )
                out.write_bytes(r.content)
                break
            except Exception as exc:
                print(i, str(exc)[:180], flush=True)
                if j == 2:
                    raise
                time.sleep(2 + j)


def name(i):
    return C / (i.replace(":", "_") + ".fits.Z")


def first(i):
    import requests

    path = name(i).with_suffix(".prefix")
    if path.exists() or name(i).exists():
        return
    for j in range(3):
        try:
            with requests.get(
                "https://dataportal.eso.org/dataPortal/file/" + i,
                headers={"Range": "bytes=0-9399999"},
                timeout=75,
                stream=True,
            ) as a:
                a.raise_for_status()
                if a.status_code != 206 or not a.headers.get(
                    "content-range", ""
                ).startswith("bytes 0-"):
                    raise ValueError("Range unsupported")
                data = a.content
                assert (
                    len(data)
                    == min(9400000, int(a.headers["content-range"].split("/")[-1]))
                    and data[:2] == b"\x1f\x9d"
                )
                path.write_bytes(data)
                print("prefix", i, flush=True)
                return
        except Exception as e:
            print(str(e)[:100], flush=True)
            if j == 2:
                raise
            time.sleep(30 * (j + 1))


def digest(instrument, i):
    import hashlib

    h = hashlib.sha256()
    if instrument == "STIS":
        with fits.open(C / (i + "_crj.fits")) as f:
            h.update(f[1].data.astype(">f4").tobytes())
            h.update(f[3].data.astype(">i2").tobytes())
            h.update(str((f[1].header["ORIENTAT"], f[1].header["EXPTIME"])).encode())
    else:
        path = name(i) if name(i).exists() else name(i).with_suffix(".prefix")
        with path.open("rb") as f:
            h.update(f.read(9400000))
    return h.hexdigest()


def catalog():
    with open("archive.csv") as f:
        return list(csv.DictReader(f))


def order(y):
    return [
        row["product"]
        for row in catalog()
        if row["group"] == str(y) and row["status"] == "used"
    ]


if __name__ == "__main__":
    C.mkdir(exist_ok=True, parents=True)
    rows = catalog()
    with ThreadPoolExecutor(2) as p:
        list(
            p.map(
                fetch, [row["product"] for row in rows if row["instrument"] == "STIS"]
            )
        )
        list(
            p.map(
                first,
                [
                    row["product"]
                    for row in rows
                    if row["instrument"] == "IRDIS" and row["status"] == "used"
                ],
            )
        )
