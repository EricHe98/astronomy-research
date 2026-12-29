"""Freeze all selected and omitted spectra by archive ID without inspecting fluxes."""

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.time import Time

C = Path("../../data/cache")
BOX = "s_ra BETWEEN 86.805 AND 86.838 AND s_dec BETWEEN -51.074 AND -51.059"


def query(name, adql):
    p = C / name
    if not p.exists():
        C.mkdir(parents=True, exist_ok=True)
        r = requests.get(
            "https://archive.eso.org/tap_obs/sync",
            params={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "QUERY": adql,
            },
            timeout=150,
        )
        r.raise_for_status()
        assert r.content.startswith(b"dp_id")
        p.write_bytes(r.content)
    return pd.read_csv(p)


def roster():
    h = query(
        "hmeta",
        f"SELECT TOP 18000 dp_id, instrument_name, target_name,t_min,t_exptime,s_ra,s_dec,obs_release_date FROM ivoa.ObsCore WHERE {BOX} AND obs_collection='HARPS' AND dataproduct_type='spectrum'",
    )
    u = query(
        "ubmeta",
        f"SELECT TOP 4000 dp_id,instrument_name,target_name,t_min,t_exptime,em_min,em_max,s_ra,s_dec FROM ivoa.ObsCore WHERE {BOX} AND instrument_name IN ('UVES','ESPRESSO','FEROS')",
    )
    assert h.obs_release_date.max() < "2026-12-28"
    h["stage"] = "skip"
    u["stage"] = np.where(
        (u.em_min < 3.824e-7) & (u.em_max > 3.889e-7), "check", "outside"
    )
    t = pd.concat([h, u], ignore_index=True)
    t["night"] = np.floor(t.t_min - 0.5).astype(int)
    t["season"] = np.floor(Time(t.t_min.values, format="mjd").decimalyear - 0.5).astype(
        int
    )
    order = t[t.stage == "skip"].sort_values(
        ["t_exptime", "t_min", "dp_id"], ascending=[False, True, True]
    )
    pick = order.groupby("night").head(4)
    t.loc[pick.index, "stage"] = np.where(pick.season < 2016, "cal", "bridge")
    t.loc[(t.instrument_name == "HARPS") & (t.t_min >= 60000), "stage"] = "late"
    print(
        t.groupby(["stage", "instrument_name"]).agg(
            {"night": "nunique", "dp_id": "size", "t_exptime": "sum"}
        )
    )
    assert len(t) == t.dp_id.nunique() == 9751
    assert (t.stage == "late").sum() == 225 and (t.stage == "check").sum() == 247
    out = t[
        ["dp_id", "instrument_name", "t_min", "t_exptime", "night", "season", "stage"]
    ].sort_values(["t_min", "dp_id"])
    raw = out.to_csv(index=False, lineterminator="\n").encode()
    assert gzip.decompress(Path("roster.csv.gz").read_bytes()) == raw
    print("Full dated roster reproduced")


if __name__ == "__main__":
    roster()
