"""Repeat spectroscopy of the DESI flare ledger with public SPARCL records."""

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/prior"
d = pd.read_csv(HERE / "dispositions.csv", dtype={"targetid": str}).set_index("rank")
FIELDS = [
    "sparcl_id",
    "ra",
    "dec",
    "data_release",
    "redshift",
    "redshift_warning",
    "specid",
    "targetid",
    "dateobs",
    "spectype",
    "survey",
    "telescope",
    "specprimary",
]


def find(cl, i):
    r = d.loc[i]
    dra = 0.0012 / np.cos(np.deg2rad(r.target_dec))
    cons = {
        "ra": [r.target_ra - dra, r.target_ra + dra],
        "dec": [r.target_dec - 0.0012, r.target_dec + 0.0012],
    }
    rec = cl.find(outfields=FIELDS, constraints=cons, limit=100).records
    assert len(rec) < 100
    return rec


def fetch(ranks):
    C.mkdir(exist_ok=True, parents=True)
    from sparcl.client import SparclClient

    cl = SparclClient(connect_timeout=40)
    print(cl.all_datasets, flush=True)
    for k in ranks:
        p = C / f"{k}.json"
        if not p.exists():
            try:
                res = find(cl, k)
                p.write_text(json.dumps(res, default=str), encoding="utf-8")
                print(k, len(res), flush=True)
                time.sleep(0.25)
            except Exception as e:
                print(k, repr(e)[:300], flush=True)
                if "429" in str(e) or k == 283:
                    raise


def spectra(ranks):
    from sparcl.client import SparclClient

    cl = SparclClient(connect_timeout=40)
    for i in ranks:
        out = C / f"{i}.npz"
        if out.exists():
            continue
        items = json.loads((C / f"{i}.json").read_text())
        recs = {r["sparcl_id"]: r for r in items}
        if not recs:
            continue
        try:
            cols = ["wavelength", "flux", "ivar", "mask"]
            rs = cl.retrieve(
                list(recs), include=["sparcl_id", "targetid", "ra", "dec"] + cols
            ).records
            assert {r["sparcl_id"] for r in rs} == set(recs)
            pack = {}
            for r in rs:
                key = r["sparcl_id"]
                assert int(r["targetid"]) == int(recs[key]["targetid"])
                for col in cols:
                    pack[key + col] = np.asarray(
                        r[col], float if col != "mask" else np.int32
                    )
            np.savez_compressed(out, **pack)
            print(i, len(rs), flush=True)
            time.sleep(0.45)
        except Exception as e:
            print(i, str(e)[:200], flush=True)
            if "429" in str(e) or i == 283:
                raise


def standards():
    """Independently labelled comparison set selected on published spectroscopy."""
    import hashlib

    import requests

    url = "https://content.cld.iop.org/journals/0004-637X/1004/2/198/revision1/apjae7083t2_mrt.txt"
    table = C.parent / "p2/mrt1"
    if not table.exists():
        table.parent.mkdir(parents=True, exist_ok=True)
        a = requests.get(url, timeout=60)
        a.raise_for_status()
        table.write_bytes(a.content)
    raw = table.read_text().splitlines()
    rows = [line for line in raw if line[11:28].isdigit()]
    assert len(rows) == 264
    print("Zhuang Table 2", hashlib.sha256(table.read_bytes()).hexdigest())
    assert (
        hashlib.sha256(table.read_bytes()).hexdigest()
        == "efc9bb1e7c1f915d1bffa2f93e327484ade3323d5d7fd10828603dc2d55b8f6e"
    )
    assert {r[11:28] for r in rows} & set(d.targetid) == {d.loc[1].targetid}
    return [
        (
            10000 + i,
            r[:10].strip(),
            r[11:28],
            float(r[41:49]),
            float(r[50:58]),
            float(r[29:34]) if r[29:34].strip() else np.nan,
            float(r[35:40]),
        )
        for i, r in enumerate(rows, 1)
        if r.startswith("SN")
        and r[77:84].startswith("Ia")
        and r[11:28] != d.loc[1].targetid
        and sum(x[11:28] == r[11:28] for x in rows) == 1
    ]


def download_all():
    pos = standards()
    from sparcl.client import SparclClient

    cl = SparclClient(connect_timeout=45)
    missing = [(i, tid) for i, name, tid, *_ in pos if not (C / f"{i}.json").exists()]
    if missing:
        records = cl.find(
            outfields=FIELDS,
            constraints={
                "targetid": [int(t) for i, t in missing],
                "data_release": ["DESI-DR1"],
            },
            limit=1000,
        ).records
        assert len(records) < 1000
        for i, tid in missing:
            a = [rec for rec in records if str(rec["targetid"]) == tid]
            if not a:
                print("absent", i)
            (C / f"{i}.json").write_text(json.dumps(a, default=str), encoding="utf-8")
    print(len(pos), "comparison systems", flush=True)
    spectra([i for i, *_ in pos] + list(d.index))


def profiles():
    """Bracketing continuum and the wings of H-alpha in the ledger rest frame."""
    from astropy.time import Time
    from scipy.stats import binned_statistic

    meta = []
    profile = []
    # 10-Angstrom bins give independent summaries of the broad shapes.
    edges = np.arange(6100.0, 7001, 10)
    for i, q in d.iterrows():
        rec = json.loads((C / f"{i}.json").read_text())
        with np.load(C / f"{i}.npz") as spec:
            for r in rec:
                sep = 3600 * np.hypot(
                    (r["ra"] - q.target_ra) * np.cos(np.radians(q.target_dec)),
                    r["dec"] - q.target_dec,
                )
                if sep > 1 or r["_dr"] == "DESI-EDR":
                    continue
                key = r["sparcl_id"]
                w, y, iv, m = [
                    spec[key + k] for k in ["wavelength", "flux", "ivar", "mask"]
                ]
                w = w / (1 + q.z_desi)
                keep = (m == 0) & (iv > 0) & np.isfinite(y)
                v = binned_statistic(w[keep], y[keep], statistic="median", bins=edges)[
                    0
                ]
                dt = Time(r["dateobs_center"].rstrip("Z"), format="isot", scale="utc")
                meta.append(
                    [
                        i,
                        key,
                        r["_dr"],
                        str(r["specid"]),
                        dt.isot[:10],
                        dt.mjd - q.min_mjd,
                        sep,
                        r["redshift"],
                        r["spectype"],
                    ]
                )
                profile.append(v)
    cols = "rank id release specid date lag offset z_pipe original".split()
    return {
        "wings": np.array(profile, dtype="f4"),
        "epoch": pd.DataFrame(meta, columns=cols).to_csv(
            index=False, lineterminator="\n"
        ),
    }


def wings(packet):
    """Line-wing fractions. Alternate continuum windows bound an important systematic."""
    from io import StringIO

    a = pd.read_csv(StringIO(str(packet["epoch"])), dtype={"specid": str})
    p = packet["wings"].astype(float)
    assert len(a) == len(p) and p.shape[1] == 90 and not a.id.duplicated().any()
    x = np.arange(6105, 7000, 10)
    ratio = []
    for row in p:
        res = []
        for windows in ([(6380, 6430), (6770, 6830)], [(6150, 6240), (6880, 6960)]):
            line = [(6460, 6520), (6610, 6670)]
            blocks = [row[(x > l) & (x < u)] for l, u in windows + line]
            if any(np.isfinite(y).sum() < len(y) * 0.75 for y in blocks):
                res.extend([np.nan] * 3)
                continue
            values = [np.nanmedian(z) for z in blocks]
            wl = np.mean(windows, axis=1)
            cont = np.interp(np.mean(line, axis=1), wl, values[:2])
            if min(cont) <= 0:
                res.extend([np.nan] * 3)
                continue
            excess = values[2:] / cont - 1
            res.extend([*excess, np.mean(excess)])
        ratio.append(res)
    a[["blue", "red", "mean", "blue_far", "red_far", "mean_far"]] = ratio
    return a


if __name__ == "__main__":
    fetch(
        list(
            dict.fromkeys(
                [283, 3, 1, 18, 9, 11, 2, 8, 13, 276, 378, 575, 671, 739, 869, 916, 968]
                + d.index.tolist()
            )
        )
    )

    download_all()
