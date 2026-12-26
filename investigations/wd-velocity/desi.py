"""Re-extract the DESI DR1 spectra for the one runner-up with coverage."""

import os
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from archive import P, sha
from astropy.io import fits
from follow import Z
from velocities import LINES, C, measure

WD = "WDJ083107.92+001331.38"


@lru_cache
def desi():
    directory = Path(os.environ.get("WD_METADATA", P)) / "wd-fast/spectra"
    directory.mkdir(exist_ok=True, parents=True)
    rows = []
    for part, digest in [
        ("exposures", "ff17d529c98498568899ff37665f3c7962b25fedfa052fa2772d938a0a6e98ca"),
        ("RVs", "d8b025a64b7e36e2bff48279a3bc519fe887aa263269e6b910a85d9ff5bac597"),
    ]:
        f = directory / f"DESI_DR1_{part}_1.0.csv.gz"
        if not f.exists():
            r = requests.get(
                "https://zenodo.org/records/23453342/files/" + f.name + "?download=1", timeout=180
            )
            r.raise_for_status()
            f.write_bytes(r.content)
        assert sha(f) == digest
        a = pd.read_csv(f, low_memory=False)
        rows.append(a[a.WDJname == WD].copy())
    x, v = rows
    q = v.query("model=='H' and fitType=='spectroscopic'")
    z = x.merge(q, validate="1:1")
    assert len(z) == len(x) == 13 and (z.TARGETID == 39627792911958938).all()
    return z.sort_values("BMJD")


def get(job):
    row, cam = job
    num = int(row.EXPOSURE)
    petal = int(row.FIBER) // 500
    f = Z / f"cframe-{cam}{petal}-{num:08d}.fits.gz"
    url = (
        f"https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/exposures/{int(row.NIGHT)}/{num:08d}/"
        + f.name
    )
    if not f.is_file():
        for attempt in range(3):
            try:
                r = requests.get(url, timeout=(20, 100))
                r.raise_for_status()
                assert r.content[:2] == b"\x1f\x8b" and len(r.content) > 1000000
                p = f.with_suffix(".part.gz")
                p.write_bytes(r.content)
                with fits.open(p) as h:
                    assert "FIBERMAP" in h and len(h["FIBERMAP"].data) > 0
                p.replace(f)
                break
            except Exception:
                if attempt == 2:
                    raise
    with fits.open(f) as h:
        v = h["FIBERMAP"].data
        (i,) = np.where(v["TARGETID"] == 39627792911958938)[0]
        assert v["FIBER"][i] == row.FIBER and h[0].header["EXPID"] == num
        w = h["WAVELENGTH"].data.astype(float)
        y = h["FLUX"].data[i].astype(float)
        iv = h["IVAR"].data[i].astype(float)
        ok = (h["MASK"].data[i] == 0) & np.isfinite(w + y + iv) & (iv > 0)
        return f.name, sha(f), num, cam, (w[ok], y[ok], iv[ok])


def main():
    x = desi()
    inputs = {}
    digest = {}
    with ThreadPoolExecutor(3) as pool:
        jobs = [pool.submit(get, (row, cam)) for cam in "br" for row in x.itertuples()]
        for job in as_completed(jobs):
            name, h, num, cam, spec = job.result()
            inputs[num, cam] = spec
            digest[name] = h
            print(name, len(spec[0]), flush=True)
    (Z / "desi.tsv").write_text(
        "".join(f"{k}\t{digest[k]}\n" for k in sorted(digest)), encoding="ascii", newline="\n"
    )
    seq = []
    for r in x.itertuples():
        output = []
        for k, rest in enumerate(LINES):
            w, y, iv = inputs[r.EXPOSURE, "b" if k else "r"]
            sel = np.abs(w / rest - 1) < 0.026
            assert sel.sum() > 55
            output.append((C * np.log(w[sel] / rest), y[sel], iv[sel]))
        seq.append((r.BMJD * 86400, r.EXPTIME, r.EXPOSURE, output))
    df = pd.DataFrame(measure(seq))
    df.to_csv(Z / "desi_lines.csv", index=False, lineterminator="\n")
    print(df[["exp", "v", "err", "v0", "omit0"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
