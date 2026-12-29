"""Retrieve public HST associations and Gaia DR4 comparison stars."""

import time, hashlib, requests
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
import pandas as pd

C = Path("../../data/cache/lens")
RA, DEC = 217.39278333, -62.676364
ASSOC = "ic3j01030 ic3j02030 icdc03010 icdc02010 icpc01010 icpc02010 icpc04010 icpc05010 icpc06010 icpc07010 icpc08010 icpc03010".split()
FIELD = """select top 20000 source_id, ref_epoch, ra, dec, ra_error, dec_error, pmra, pmdec, pmra_error, pmdec_error, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak
from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',217.39278333,-62.676364,0.038)) order by source_id"""
ESA = "https://gea.esac.esa.int/"


def fetch(name, fname):
    C.mkdir(exist_ok=True, parents=True)
    f = C / fname
    if not f.exists():
        for i in range(4):
            try:
                z = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file/",
                    params={"uri": "mast:HST/product/" + fname},
                    timeout=(15, 100),
                )
                z.raise_for_status()
                assert z.content[:6] == b"SIMPLE" and len(z.content) % 2880 == 0
                f.write_bytes(z.content)
                break
            except Exception as e:
                print(name, type(e).__name__, str(e)[:120], flush=True)
                if i == 3:
                    raise
                time.sleep(i * 3 + 1)
    return f


def members(name):
    m = fits.getdata(fetch(name, name + "_asn.fits"), 1)
    return [x["MEMNAME"].lower().strip() for x in m if x["MEMTYPE"].startswith("EXP")]


def tap(query):
    C.mkdir(exist_ok=True, parents=True)
    fn = C / (hashlib.sha256(query.encode()).hexdigest()[:20] + ".csv")
    if not fn.exists():
        response = requests.post(
            ESA + "tap-server/tap/async",
            data={
                "LANG": "ADQL",
                "REQUEST": "doQuery",
                "FORMAT": "csv",
                "QUERY": query,
                "PHASE": "RUN",
            },
            allow_redirects=False,
            timeout=60,
        )
        response.raise_for_status()
        job = response.headers["Location"].replace("http:", "https:")
        for _ in range(180):
            time.sleep(4)
            r = requests.get(job + "/phase", timeout=45)
            r.raise_for_status()
            if r.text.strip() == "COMPLETED":
                break
            if r.text.strip() in ("ERROR", "ABORTED"):
                raise ValueError(requests.get(job + "/error", timeout=45).text[:800])
        else:
            raise TimeoutError(job)
        r = requests.get(job + "/results/result", timeout=90)
        r.raise_for_status()
        assert "source_id" in r.text.splitlines()[0].lower()
        fn.write_bytes(r.content)
    return pd.read_csv(fn, dtype={"source_id": str})


def images():
    frames = [x for k in ASSOC for x in members(k)]
    assert len(frames) == len(set(frames)) == 120

    def one(x):
        try:
            f = fetch(x, x + "_flc.fits")
            h = fits.getheader(f)
            assert h["FILTER"] == "F555W" and h["ROOTNAME"].lower() == x
            print(x, h["EXPTIME"], flush=True)
        except Exception as e:
            print("failed", x, str(e)[:120], flush=True)
            return x

    with ThreadPoolExecutor(4) as workers:
        failed = list(filter(None, workers.map(one, frames)))
    assert not failed, failed


if __name__ == "__main__":
    tap(FIELD)
    images()
