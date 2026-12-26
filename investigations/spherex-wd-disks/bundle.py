"""Package sufficient statistics for offline replay, excluding survey images."""

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

FILE = Path("atlas.json.gz")
ROSTER = pd.read_csv("sample.csv", dtype={"dr3": str}).set_index("wd")


def compact(t):
    return json.loads(t.to_json(orient="split", index=False, double_precision=10))


def expand(t):
    return pd.DataFrame(**t)


def dump(obj, p):
    buf = json.dumps(obj, separators=(",", ":"), sort_keys=True, allow_nan=False).encode()
    with p.open("wb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z:
        z.write(buf)


def load(p=FILE):
    with gzip.open(p, "rt", encoding="utf-8") as f:
        return json.load(f)


def build(subset=None):
    from ancillary import atmospheres, crossmatch, history, irac_log, response
    from archive import C, get, inventory
    from extract import stress

    stars = {}
    files = {}
    pub = get(
        C / "priority/Binned_SPHEREx_Spectra.csv",
        "https://zenodo.org/api/records/25224938/files/Binned_SPHEREx_Spectra.csv/content",
    )
    prior = pd.read_csv(pub, dtype={"gaia_dr3": str})
    irac = irac_log()
    for n in subset or ROSTER.index.tolist():
        f = C / n
        g = ROSTER.loc[n]
        x = pd.read_csv(f / "fits.csv", float_precision="round_trip")
        source = {Path(u).stem: u.split("/spherex/")[1].split("/")[0] for u in inventory(n)}
        assert set(source) == set(x.id) and len(source) == len(x)
        x = stress(n, x)
        x["release"] = x.id.map(source)
        # Compact high-precision quantities without rounding exposure clocks.
        x = x.round({k: 6 for k in x if k not in ["mjd", "start", "end", "wl", "bw"]})
        info = crossmatch(n)
        w = []
        for m in ["mep", "signed"]:
            rows, meta = history(n, m)
            info[m] = meta
            w.extend(rows)
        old = prior[prior.gaia_dr3 == g.dr3]
        info["published_bins"] = compact(
            old[["effective_wavelength_um", "flux_mJy", "measurement_uncertainty_mJy"]]
        )
        info["spitzer"] = compact(irac[irac.wd == n].drop(columns="wd"))
        info["history"] = compact(pd.DataFrame(w).drop(columns="wd", errors="ignore").round(6))
        info["exposures"] = compact(x)
        stars[n] = info
        for file in list(f.glob("*.csv")) + list(f.glob("*_gaia.xml")):
            if file.name in ["fits.csv", "partial.csv", "neo.csv"]:
                continue
            files[str(file.relative_to(C).as_posix())] = hashlib.sha256(file.read_bytes()).hexdigest()
    payload = {
        "schema": 1,
        "stars": stars,
        "response": response(),
        "models": atmospheres(),
        "input_sha256": files,
    }
    for pat in ["dr?_*.csv", "Table_D?", "w?.txt", "*13119*.tex", "priority/Binned*csv"]:
        for p in C.glob(pat):
            files[p.relative_to(C).as_posix()] = hashlib.sha256(p.read_bytes()).hexdigest()

    # Nulls for missing astrometry, never stringified floats for source IDs.
    def safe(x):
        if isinstance(x, dict):
            return {k: safe(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [safe(v) for v in x]
        if isinstance(x, float) and not np.isfinite(x):
            return None
        return x

    return safe(payload)


if __name__ == "__main__":
    dump(build(), FILE)
