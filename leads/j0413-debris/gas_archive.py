"""Acquire individual SDSS spectra in a resumable, validated cache."""

import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO

import pandas as pd
import requests
from astropy.io import fits
from gas_sample import BASE, LEGACY, SDSS, D, sha

S = D / "spectra"
S.mkdir(exist_ok=True)
MIRRORS = [SDSS[2], SDSS[0], SDSS[1]]


def sources(key):
    if "-" in key:
        plate = key.split("-")[0]
        run = "v5_13_2" if int(plate) > 4000 else "26"
        sub = "sdss4-dr17-eboss" if int(plate) > 4000 else "sdss2-dr8-sdss"
        name = f"spec-{key}.fits"
        tails = [
            f"dr17/sdss/spectro/redux/{run}/spectra/lite/{plate}/",
            f"dr18/prior-surveys/{sub}/spectro/redux/{run}/spectra/lite/{plate}/",
            f"dr17/sdss/spectro/redux/{run}/spectra/{plate}/",
            f"dr17/eboss/spectro/redux/{run}/spectra/lite/{plate}/",
        ]
        return name, [u + tail + name for u in MIRRORS for tail in tails]
    assert key.isdigit()
    suffix = key.zfill(4)[-4:]
    name = "mwmStar-0.8.1-" + key + ".fits"
    return name, [u + BASE + f"spectra/star/{suffix[:2]}/{suffix[2:]}/" + name for u in MIRRORS]


def inspect(b, key):
    if not b.startswith(b"SIMPLE") or len(b) % 2880:
        raise ValueError("incomplete FITS")
    with fits.open(BytesIO(b), memmap=False) as hd:
        if "-" in key:
            assert tuple(int(hd[0].header[k]) for k in ["PLATEID", "MJD", "FIBERID"]) == tuple(
                map(int, key.split("-"))
            )
            assert {"flux", "loglam", "ivar"}.issubset(set(c.lower() for c in hd[1].columns.names))
        else:
            assert int(hd[0].header["SDSS_ID"]) == int(key)
        for ext in hd[1:]:
            if ext.header.get("NAXIS2", 0) > 0:
                assert ext.fileinfo()["datLoc"] + ext.fileinfo()["datSpan"] <= len(b)
                if ext.header.get("DATASUM") is not None:
                    assert ext.verify_datasum() == 1


def getfile(key):
    name, urls = sources(key)
    f = S / name
    if f.exists():
        return f
    # Reuse connections per worker, keeping simultaneous transfers bounded.
    for ix in range(2 * len(urls)):
        u = urls[ix % len(urls)]
        try:
            r = connection().get(u, timeout=(20, 70))
            r.raise_for_status()
            inspect(r.content, key)
            p = f.with_suffix(".part")
            p.write_bytes(r.content)
            p.replace(f)
            time.sleep(0.3)
            return f
        except (OSError, ValueError) as ex:
            if ix == 0:
                print(name, type(ex).__name__, str(ex)[:98], flush=True)
            if ix == 2 * len(urls) - 1:
                raise
            time.sleep(1 + ix)
    raise OSError(key)


LOCAL = threading.local()


def connection():
    if not hasattr(LOCAL, "session"):
        LOCAL.session = requests.Session()
    return LOCAL.session


def attempt(key):
    try:
        return getfile(key)
    except (OSError, ValueError, AssertionError) as exc:
        print("unresolved", key, type(exc).__name__, flush=True)
        return None


def run(keys, mode):
    keys = sorted(set(keys))
    results = []
    with ThreadPoolExecutor(2) as p:
        for i, f in enumerate(p.map(attempt, keys), 1):
            if f is not None:
                results.append((f.name, sha(f)))
            if i % 100 == 0 or i == len(keys):
                print(mode, i, len(keys), flush=True)
    if len(results) != len(keys):
        raise OSError(f"{len(keys) - len(results)} incomplete spectra. Re-run to resume.")
    output = D / (mode + "_spectra.tsv")
    pd.DataFrame(results, columns=["file", "sha256"]).to_csv(
        output, sep="\t", lineterminator="\n", index=False
    )
    print(sha(output))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "legacy":
        keys = [item for v in LEGACY.values() for item in v]
    else:
        from gas_sample import panel

        if mode == "survey":
            from gas_results import calibrated

            assert calibrated()
        keys = panel(mode).sdss_id.astype(str).tolist()
    run(keys, mode)
