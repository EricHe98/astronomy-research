"""Public catalogue and observing metadata retrieval. Do not use fluxes here."""
from pathlib import Path
from hashlib import sha256
import json
import time
import numpy as np
import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
CACHE = HERE.parents[1] / "data/cache/roman-variable-ids"
OGLE = "https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/"
RAW = "https://raw.githubusercontent.com/"
CAO = (RAW + "macrogrants/skydex/3fcfac3ff962f14dd1d8af9ab2b4ad5aa80e1b9c/"
       "findings/code/roman-lmc-short-period-variable-candidates/")
OLD = (RAW + "EricHe98/roman-m13g/458a491c95858be02c61bec340d77265f5eb5787/"
       "investigations/lmc/sample/sample.csv")
BANDS = {"ecl":"ecl ell", "rrlyr":"RRab RRc RRd aRRd", "acep":"acepF acep1O",
         "cep":"cepF cep1O cep2O cep1O2O cep1O2O3O cep1O3O cep2O3O cepF1O cepF1O2O",
         "t2cep":"t2cep", "hb":"hb", "dsct":"dsct"}
PER = "dsct_dateA_confirmed dsct_dateA_not_confirmed dsct_dateA_not_measurable ea ew rot_ell rrl uncl".split()
FILES = {}


def read(key):
    return pd.read_csv(HERE / (key + ".csv"), keep_default_na=False)


def save(frame, key):
    frame.to_csv(HERE / (key + ".csv"), index=False, float_format="%.15g", lineterminator="\n")


def get(name, url, header=False):
    CACHE.mkdir(exist_ok=True, parents=True)
    path = CACHE / name
    if not path.exists():
        for attempt in range(4):
            try:
                kw = {"headers":{"Range":"bytes=0-131071"}} if header else {}
                r = requests.get(url, timeout=(15, 100), **kw)
                r.raise_for_status()
                raw = r.content
                if header:
                    assert r.status_code == 206
                    raw = raw[:raw.index(b"\n...\n") + 5]
                if len(raw) < 12 or b"<html" in raw[:400].lower():
                    raise ValueError(url)
                path.write_bytes(raw)
                break
            except (requests.RequestException, ValueError):
                if attempt == 3:
                    raise
                time.sleep(3 * (attempt + 1))
    FILES[name] = dict(file=name, url=url, bytes=path.stat().st_size,
                       sha256=sha256(path.read_bytes()).hexdigest())
    return path


def ogle(cls, name):
    return get(cls+"_"+name, OGLE+cls+"/"+name)


def catalogues():
    for cls, names in BANDS.items():
        for name in ["README", "ident.dat"] + [n+".dat" for n in names.split()]:
            ogle(cls, name)
    get("excluded.csv", OLD)
    save(pd.DataFrame(FILES.values()), "optical_sources")


if __name__ == "__main__":
    catalogues()
