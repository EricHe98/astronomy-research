"""Gaia DR4 transit photometry and dispersed samples. Download to the ignored cache only."""

import gzip
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/pinwheel")
C.mkdir(parents=True, exist_ok=True)
ESA = "https://gea.esac.esa.int/"


def download(p, url, params, token, timeout=240):
    if not p.exists():
        for i in range(8):
            try:
                r = requests.get(url, params=params, timeout=(24, timeout))
                r.raise_for_status()
                b = r.content
                if (
                    not b.startswith(b"PK")
                    and not b.startswith(b"\x1f\x8b")
                    and token not in b[:6000]
                ):
                    raise ValueError(repr(b[:250]))
                p.write_bytes(b)
                break
            except Exception as e:
                print(p.name, i, type(e).__name__, flush=True)
                if i == 7:
                    raise
                time.sleep(7)
    return p


def data(ids, kind):
    from hashlib import sha256

    code = kind + "_" + sha256(",".join(ids).encode()).hexdigest()[:20]
    p = download(
        C / (code + ".bin"),
        ESA + "data-server/data",
        dict(
            RETRIEVAL_TYPE=kind,
            ID=",".join(ids),
            RELEASE="Gaia DR4",
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            VALID_DATA="false",
        ),
        b"source_id",
    )
    b = p.read_bytes()
    if b.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            parts = [z.read(k) for k in z.namelist() if k.endswith((".csv", ".csv.gz"))]
    else:
        parts = [b]
    d = pd.concat(
        [
            pd.read_csv(
                io.BytesIO(gzip.decompress(x) if x.startswith(b"\x1f\x8b") else x),
                dtype={"source_id": str, "transit_id": str},
            )
            for x in parts
        ],
        ignore_index=True,
    )
    assert set(d.source_id) == set(ids)
    return d


IDS = {
    53: "5868384073377056384",
    57: "5850593970891000576",
    69: "5875086524484367232",
    70: "5882096598319863936",
    76: "5942970269284633856",
    81: "5963218085100054656",
    95: "4053759222599074048",
    103: "4042922573453831936",
    113: "4153716198275554176",
    117: "4255995179389985664",
    118: "4155846540722266496",
    119: "4155241083467432960",
    121: "4258284534415364224",
    135: "2058985262750809088",
    155: "2006888825592397440",
    104: "4069167258796371712",
    -104: "4069167263106869632",
}


def get(kind, control=True):
    ids = [x for k, x in IDS.items() if (abs(k) != 104) == control]
    from concurrent.futures import ThreadPoolExecutor

    def one(i):
        return data([i], kind)

    with ThreadPoolExecutor(3) as pool:
        d = pd.concat(list(pool.map(one, ids)), ignore_index=True)
    d["wr"] = d.source_id.map({v: k for k, v in IDS.items()})
    return d


# Every eighth object in descending BP-RP order from the control query
FIELD = [
    "4066150027090216960",
    "4069047794294634496",
    "4066141304043307648",
    "4069065145966203008",
    "4069058892490280064",
    "4066143498739501184",
    "4069049065605226112",
    "4069050852311390336",
]


# Catalogue G values for the field spectra are used only in the sensitivity
# calculation for a fully transmitted outer companion.
FIELD_G = [13.141874, 13.092403, 13.067782, 12.858922, 12.936667, 13.258115, 13.221978, 12.564451]


def crowding(ids):
    """Retain untreated RP neighbours in target transit order without rounding IDs."""
    x = data([IDS[104]], "EPOCH_SPECTRUM_XP_CROWDING").set_index("transit_id", verify_integrity=True)
    assert set(x.index) == set(map(str, ids))
    x = x.loc[list(map(str, ids))]
    return x[["rp_untreated_blending_sources", "rp_untreated_contaminating_sources"]].fillna("").to_numpy(dtype=str)


def pack():
    from concurrent.futures import ThreadPoolExecutor

    import keck
    import measure as m

    out = {}

    def make(k):
        return pd.concat([get(k, True), get(k, False)], ignore_index=True)

    d = make("EPOCH_SPECTRUM_XP")
    p = make("EPOCH_PHOTOMETRY")
    u = d.merge(
        p[["transit_id", "wr", "g_n_obs", "g_obs_time", "g_mag", "g_flux_over_error"]],
        how="outer",
        on=["wr", "transit_id"],
        validate="1:1",
    )
    u = u.sort_values(["wr", "g_obs_time", "transit_id"]).reset_index(drop=True)
    a = data([IDS[104]], "EPOCH_ASTROMETRY")
    theta = {}
    for r in a.itertuples():
        z = m.v(r.scan_pos_angle)
        theta[r.transit_id] = np.nanmedian(z) if np.any(np.isfinite(z)) else np.nan
    out["transit"] = u.transit_id.to_numpy(dtype="int64")
    out["visits"] = np.column_stack(
        [
            u.wr,
            u.g_obs_time,
            u.g_mag,
            u.g_n_obs,
            u.g_flux_over_error,
            u.transit_id.where(u.wr == 104).map(theta),
            u.window_class,
            u.rp_gate,
            u.rp_ccd_proc_flags,
            u.bp_gate,
            u.bp_ccd_proc_flags,
        ]
    )
    out["crowding"] = crowding(out["transit"][u.wr == 104])
    refs = [data([i], "EPOCH_SPECTRUM_XP") for i in FIELD]
    for b in ("bp", "rp"):
        out[b] = m.spectra(u, b).astype("f4")
        out[b + "_field"] = np.vstack([m.spectra(q, b) for q in refs]).astype("f4")
    out["field"] = np.repeat(np.arange(len(FIELD)), [len(q) for q in refs])
    # Project contaminant templates onto the real sample coordinates.
    # No charge or outlier rejection is undone for the index measurement.
    grid = np.arange(0, 61, 0.25)

    def resample(row):
        x = m.v(row.rp_pseudo_wavelength)
        if len(x) != 60:
            return np.full(len(grid), np.nan)
        return np.interp(grid, x, m.v(row.rp_flux), left=np.nan, right=np.nan)

    templates = []
    for q in refs:
        y = np.array([resample(row) for row in q.itertuples() if m.line(row, "rp") is not None])
        templates.append(pd.DataFrame(y).median().fillna(0).to_numpy())
    out["templates"] = np.array(templates).astype("f4")
    out["field_g"] = np.array(FIELD_G)
    primary = u[u.wr == 104]
    out["primary_rp"] = np.array([resample(r) for r in primary.itertuples()]).astype("f4")
    # Fail a rebuild if any usable bright or dim negative-offset scan has
    # invalid samples contributing to the additional RP 32..35 comparison.
    for row in primary.itertuples():
        angle = theta.get(row.transit_id, np.nan)
        offset = 0.977 / 0.05893 * np.cos(np.deg2rad(angle - 74.7))
        if not (offset < -5 and (row.g_mag < 12 or row.g_mag >= 13)) or m.line(row, "rp") is None:
            continue
        wave = m.v(row.rp_pseudo_wavelength)
        used = (wave > 30.75) & (wave < 36.25)
        assert wave[used].min() <= 32 and wave[used].max() >= 35
        if pd.notna(row.rp_masked_samples):
            assert not used[m.v(row.rp_masked_samples).astype(int)].any()
        err = m.v(row.rp_flux_error)[used]
        assert np.all((err > 0) & (m.v(row.rp_flux)[used]/err > 8))
    out["asas"] = keck.asas().to_numpy()
    for k in ("lris", "nirspec"):
        rows = keck.roster(k)
        with ThreadPoolExecutor(4) as pool:
            paths = list(pool.map(keck.raw, rows.itertuples()))
        tab, prof = keck.measurements(paths)
        tab["hjd"] = keck.dates(tab)
        tab = tab.merge(
            rows[["koaid", "ra", "dec"]], left_on="key", right_on="koaid", validate="1:1"
        )
        out[k + "_key"] = tab.key.to_numpy(dtype="U30")
        out[k + "_frame"] = tab[
            ["hjd", "xc", "yc", "peak", "counts", "error", "slit", "ra", "dec", "clip"]
        ].to_numpy()
        out[k] = np.stack([prof[s] for s in tab.key]).astype("f4")
        if k == "lris":
            out["spatial"] = np.stack(
                [keck.spatial(keck.C / r.key, r) for r in tab.itertuples()]
            ).astype("f4")
    return out


if __name__ == "__main__":
    import sys

    products = pack()
    if sys.argv[1:] == ["--write"]:
        np.savez_compressed("observations.npz", **products)
    elif sys.argv[1:] == ["--check"]:
        with np.load("observations.npz") as known:
            assert set(known.files) == set(products)
            for k, v in products.items():
                if v.dtype.kind == "f":
                    np.testing.assert_allclose(known[k], v, rtol=2e-7, atol=2e-8, err_msg=k)
                else:
                    np.testing.assert_array_equal(known[k], v, err_msg=k)
    else:
        raise SystemExit("choose --write or --check")
    print("Archive reduction passed", len(products), "arrays")
