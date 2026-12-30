"""Fetch only public registered products and reference stars. Full images stay in the ignored cache."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys, time, hashlib
import requests
from astropy.io import fits
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/egg-nebula"
FAMILIES = {
    "02": [f"j8gh550{i}1" for i in (1, 2, 3)],
    "16": [f"jd9j010{i}0" for i in (1, 2, 3)],
}


FAMILIES.update(
    {
        "14": ["jc9d01010"],
        "24": [f"jfit020{i}0" for i in (1, 2, 3)],
        "09": ["ib1m01021", "ib1m01011"],
        "hr": ["j8di81011", "j8di81041", "j8di81051"],
    }
)


def fetch(product):
    p = C / (
        product + ("_drc.fits" if product.startswith(("j8gh", "jc9d")) else "_drz.fits")
    )
    if not p.exists():
        for attempt in range(5):
            try:
                with requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file/",
                    params={"uri": "mast:HST/product/" + p.name},
                    stream=True,
                    timeout=(30, 180),
                ) as r:
                    r.raise_for_status()
                    tmp = p.with_suffix(".part")
                    with tmp.open("wb") as out:
                        for block in r.iter_content(2**20):
                            out.write(block)
                    with fits.open(tmp) as h:
                        assert h["SCI"].data.shape == h["WHT"].data.shape
                        assert (
                            h[0]
                            .header.get("ROOTNAME", product)
                            .lower()
                            .startswith(product[:6])
                        )
                        assert h[0].header["TELESCOP"] == "HST"
                    tmp.replace(p)
                    break
            except Exception as e:
                print(p.name, repr(e)[:155], flush=True)
                if (
                    attempt == 4
                    or getattr(getattr(e, "response", None), "status_code", 0) == 404
                ):
                    raise
                time.sleep(attempt * 4 + 3)
    with fits.open(p) as h:
        k = h[0].header
        print(
            product,
            *[
                k.get(s)
                for s in (
                    "EXPSTART",
                    "EXPTIME",
                    "FILTER1",
                    "FILTER2",
                    "FILTER",
                    "PA_V3",
                )
            ],
            h["SCI"].data.shape,
            h["SCI"].header.get("WCSNAME"),
            hashlib.file_digest(p.open("rb"), "sha256").hexdigest(),
            flush=True,
        )


def gaia():
    q = """select source_id,ra,dec,parallax,pmra,pmdec,pmra_error,pmdec_error,phot_g_mean_mag,bp_rp,ruwe from gaiadr3.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',315.5785,36.69475,0.052)) and phot_g_mean_mag<20.5 and pmra is not null and ruwe<1.4 order by source_id"""
    p = C / ("stars-" + hashlib.sha256(q.encode()).hexdigest()[:10] + ".csv")
    if not p.exists():
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
            timeout=120,
        )
        r.raise_for_status()
        assert r.content.startswith(b"source_id")
        p.write_bytes(r.content)
    d = pd.read_csv(p, dtype={"source_id": str})
    assert not d.source_id.duplicated().any()
    return d


if __name__ == "__main__":
    C.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        results = [pool.submit(fetch, s) for f in sys.argv[1:] for s in FAMILIES[f]]
        print("Gaia", len(gaia()), flush=True)
        for fut in results:
            fut.result()
