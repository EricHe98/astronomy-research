from pathlib import Path
import requests, io, csv, time
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/patroclus"


def roster():
    with (ROOT / "frames.csv").open() as f:
        return list(csv.DictReader(f))


def image(r):
    root = r["root"]
    dest = C / (root + "_flt.fits")
    if not dest.exists():
        C.mkdir(parents=True, exist_ok=True)
        for i in range(4):
            try:
                u = "mast:HST/product/" + dest.name
                resp = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file/",
                    params={"uri": u},
                    timeout=(20, 140),
                )
                resp.raise_for_status()
                with fits.open(io.BytesIO(resp.content)) as h:
                    hd = h[0].header
                    assert hd["ROOTNAME"].lower() == root and hd["FILTER"] == r["band"]
                    assert (
                        abs(hd["EXPTIME"] - float(r["sec"])) < 0.1
                        and abs(hd["EXPSTART"] - float(r["start"])) < 0.0002
                    )
                    assert h["SCI"].data.ndim == 2
                dest.write_bytes(resp.content)
                break
            except Exception as e:
                if (
                    i == 3
                    or getattr(getattr(e, "response", None), "status_code", 0) == 404
                ):
                    raise
                time.sleep(2 + i)
    return dest


def batch():
    def tryone(r):
        try:
            return image(r).stat().st_size
        except Exception as e:
            return r["root"], str(e)[:130]

    with ThreadPoolExecutor(5) as pool:
        for i, u in enumerate(pool.map(tryone, roster())):
            if isinstance(u, tuple) or i % 18 == 0:
                print(i, u, flush=True)


if __name__ == "__main__":
    batch()
