"""Rebuild the literature cohort and the epoch packet. No Gaia orbit in the solver."""

import csv
import io
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

C = Path("../../data/cache")
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
GIANT = [8410637, 7037405, 9540226, 9970396]


def retrieve(key, url, params, required):
    import requests

    f = C / key
    if not f.exists():
        C.mkdir(parents=True, exist_ok=True)
        r = requests.get(url, params=params, timeout=(24, 300))
        r.raise_for_status()
        if required not in r.content and not r.content.startswith(b"PK"):
            raise ValueError(f"Unexpected {key} response: {r.text[:100]}")
        f.write_bytes(r.content)
    return f.read_bytes()


def viz(key, params, required):
    b = retrieve(key, VIZ, params, required)
    rows = [x for x in b.decode().splitlines() if x.strip() and not x.startswith("#")]
    return pd.read_csv(
        io.StringIO("\n".join(rows[:1] + rows[3:])), sep="\t", dtype={"Source": str}
    )


def literature():
    d = viz(
        "roster",
        {"-source": "J/MNRAS/474/4322/orbits2", "-out.max": 99, "-out.all": 1},
        b"orbits2",
    )
    assert len(d) == d.KIC.nunique() == 24
    # Brogaard et al. 2018, Table 3. Angles for the eclipsed red giant.
    b = pd.DataFrame(
        [
            [
                7037405,
                "19:31:54.293",
                "42:32:51.65",
                207.10849,
                54988.3929,
                0.2364,
                311.30,
                23.728,
                25.00,
            ],
            [
                9540226,
                "19:48:08.158",
                "46:11:54.49",
                175.44301,
                55161.096,
                0.38782,
                3.32,
                23.191,
                31.90,
            ],
            [
                9970396,
                "19:54:50.352",
                "46:49:58.91",
                235.29861,
                55052.4477,
                0.1942,
                314.2,
                20.971,
                24.64,
            ],
        ],
        columns=["KIC", "ra", "dec", "P", "tr", "e", "w", "K1", "K2"],
    )
    from astropy.coordinates import SkyCoord

    pos = SkyCoord(b.ra.tolist(), b.dec.tolist(), unit=("hourangle", "deg"))
    b["_RA"], b["_DE"] = pos.ra.deg, pos.dec.deg
    b.w = np.deg2rad(b.w)
    nu = np.pi / 2 - b.w
    e0 = np.arctan2(np.sqrt(1 - b.e**2) * np.sin(nu), np.cos(nu) + b.e)
    b["tp"] = b.tr + 2400000 - b.P * (e0 - b.e * np.sin(e0)) / (2 * np.pi)
    # Frandsen et al. 2013, spectroscopic elements + joint period.
    b = pd.concat(
        [
            b,
            pd.DataFrame(
                [
                    {
                        "KIC": 8410637,
                        "_RA": 282.158720,
                        "_DE": 44.486069,
                        "P": 408.3241,
                        "tp": 2455812.19,
                        "e": 0.6888,
                        "w": np.deg2rad(300.88),
                        "K1": 25.85,
                        "K2": 30.17,
                    }
                ]
            ),
        ],
        ignore_index=True,
    )
    for k in [1, 2]:
        b[f"a{k}"] = (
            b[f"K{k}"] * b.P * 86400 * np.sqrt(1 - b.e**2) / (2 * np.pi * 299792.458)
        )
    keep = ["KIC", "_RA", "_DE", "P", "e", "w", "tp", "a1", "a2"]
    cols = keep + [j + x for x in keep[3:] for j in ("E_", "e_")]
    out = pd.concat([b[keep], d[cols]], ignore_index=True)
    return out[cols].rename(columns={"_RA": "ra", "_DE": "dec"})


def match(row):
    sky = viz(
        f"cone-{row.KIC}",
        {
            "-source": "I/355/gaiadr3",
            "-c": f"{row.ra:.7f} {row.dec:+.7f}",
            "-c.rs": "12",
            "-out": "Source,RA_ICRS,DE_ICRS,Gmag",
            "-out.max": 100,
        },
        b"Gmag",
    )
    sky["dist"] = 3600 * np.hypot(
        (sky.RA_ICRS - row.ra) * np.cos(np.deg2rad(row.dec)), sky.DE_ICRS - row.dec
    )
    sky = sky.sort_values("dist")
    main = sky.iloc[0]
    assert main.dist < 1.5 and main.Gmag < 16 and str(main.Source).strip().isdigit(), (
        row.KIC
    )
    other = sky.iloc[1:]
    close = other[other.dist < 4]
    return [
        row.KIC,
        str(main.Source).strip(),
        main.dist,
        main.Gmag,
        len(close),
        other.Gmag.min(),
    ]


def roster():
    d = literature()
    with ThreadPoolExecutor(3) as pool:
        matched = pd.DataFrame(
            pool.map(match, d.itertuples()),
            columns=[
                "KIC",
                "source_id",
                "distance_arcsec",
                "G",
                "neighbors4",
                "brightest_other12",
            ],
        )
    assert matched.source_id.nunique() == 28
    return d.merge(matched, on="KIC", validate="one_to_one")


def gaia(ids):
    """Gaia DataLink, caching by explicit ordered request and release."""
    import gzip
    import zipfile
    from hashlib import sha256

    src = ",".join(map(str, ids))
    b = retrieve(
        "DR4-ast-" + sha256(src.encode()).hexdigest()[:16],
        "https://gea.esac.esa.int/data-server/data",
        {
            "RETRIEVAL_TYPE": "EPOCH_ASTROMETRY",
            "ID": src,
            "RELEASE": "Gaia DR4",
            "FORMAT": "csv",
            "DATA_STRUCTURE": "DATAMODEL_GAIA",
            "VALID_DATA": "false",
        },
        b"source_id",
    )
    if b.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(b)) as h:
            parts = [h.read(k) for k in h.namelist() if k.endswith((".csv", ".csv.gz"))]
    else:
        parts = [b]
    rows = []
    for part in parts:
        if part.startswith(b"\x1f\x8b"):
            part = gzip.decompress(part)
        rows.extend(csv.DictReader(io.StringIO(part.decode())))
    assert {r["source_id"] for r in rows} <= set(ids)
    return rows


def vec(s):
    return np.asarray([float(x.strip() or "nan") for x in s.strip("()").split(",")])


def reduce_sky(group, row):
    from astropy.time import Time

    a = []
    assert len(group) == len({v["transit_id"] for v in group})
    for obs in group:
        assert str(row.source_id) == obs["source_id"]
        assert (
            np.hypot(
                (float(obs["ra0"]) - row.ra) * np.cos(np.deg2rad(row.dec)),
                float(obs["dec0"]) - row.dec,
            )
            * 3600
            < 2
        )
        if not obs["obs_time_bary_corr"] or not obs["parallax_factor_al"]:
            continue
        t = (vec(obs["obs_time_tcb"]) + float(obs["obs_time_bary_corr"])) / 86400e9
        pa, y, e = map(
            vec,
            (
                obs["scan_pos_angle"],
                obs["centroid_pos_al"],
                obs["centroid_pos_error_al"],
            ),
        )
        ok = np.array(
            [v.strip() == "true" for v in obs["used_by_agis_al"].strip("()").split(",")]
        )
        ok[0] = False
        ok &= (e > 0) & np.isfinite(t + pa + y + e)
        if ok.sum() < 3:
            continue
        mid = np.median(y[ok])
        scale = max(np.median(e[ok]), 1.4826 * np.median(abs(y[ok] - mid)))
        flag = int(obs["blended"] == "true" or obs["multipeak"] == "true")
        a.append(
            [
                np.median(t[ok]),
                np.median(pa[ok]),
                float(obs["parallax_factor_al"]),
                mid,
                1.2533 * scale / np.sqrt(ok.sum()),
                ok.sum(),
                flag,
                np.median(vec(obs["gates"])[ok]),
                (int(obs["transit_id"]) >> 15) & 3,
            ]
        )
    if not a:
        return np.empty((0, 9))
    v = np.array(sorted(a))
    v[:, 0] = Time(2455197.5, v[:, 0], format="jd", scale="tcb").tdb.jd - 2450000
    return v


def epoch(d):
    from collections import defaultdict

    byid = defaultdict(list)
    for j in range(0, len(d), 4):
        ids = list(d.source_id.iloc[j : j + 4])
        for obs in gaia(ids):
            byid[obs["source_id"]].append(obs)
    out = {str(r.KIC): reduce_sky(byid[r.source_id], r) for r in d.itertuples()}
    return out


def tap(sql):
    """Keep query identity in the cache key. Validate response before storing."""
    from hashlib import sha256

    import requests

    f = C / ("lookup-" + sha256(sql.encode()).hexdigest()[:20] + ".csv")
    if not f.exists():
        params = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql}
        for method in ("POST", "GET"):
            try:
                r = requests.request(
                    method,
                    "https://gea.esac.esa.int/tap-server/tap/sync",
                    **({"data": params} if method == "POST" else {"params": params}),
                    timeout=(20, 150),
                )
                r.raise_for_status()
                if "source_id" in r.text.splitlines()[0]:
                    f.write_bytes(r.content)
                    break
            except requests.RequestException:
                if method == "GET":
                    raise
    return pd.read_csv(f, dtype={"source_id": str, "dr3_source_id": str})


def mapped(d):
    ids = ",".join(d.source_id)
    a = tap(
        f"SELECT dr3_source_id,source_id,angular_distance,probable_match FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({ids})"
    )
    ids = ",".join(a.source_id)
    b = tap(
        f"SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,f.has_epoch_astrometry FROM gaiadr4.gaia_source g JOIN gaiadr4.all_source_flags f ON g.source_id=f.source_id WHERE g.source_id IN ({ids})"
    )
    a = a.merge(b, on="source_id", how="left", validate="many_to_one")
    good = a[a.probable_match]
    x = d.rename(columns={"source_id": "dr3_source_id"}).merge(
        good[["dr3_source_id", "source_id", "phot_g_mean_mag", "has_epoch_astrometry"]],
        how="left",
        on="dr3_source_id",
        validate="one_to_one",
    )
    assert set(x.loc[x.source_id.isna(), "KIC"]) == {11152054}
    assert x.has_epoch_astrometry.dropna().all()
    other = a[~a.probable_match].groupby("dr3_source_id").phot_g_mean_mag.min()
    x["other_DR4"] = x.dr3_source_id.map(other)
    return x


def packet():
    from motion import split

    d = roster()
    new = mapped(d)
    # Reuse the original batches where the DR3 ID stayed the same.
    z = epoch(d)
    added = new[new.source_id.notna() & (new.source_id != new.dr3_source_id)]
    z.update(epoch(added))
    assert {int(k) for k, v in z.items() if not len(v)} == {11152054}
    np.savez_compressed(
        C / "train.npz",
        **{
            k: (v[split(v)] if len(v) else v)
            for k, v in z.items()
            if int(k) not in GIANT
        },
    )
    np.savez_compressed(C / "sky.npz", **z)
    new.to_csv(C / "orbits.csv", index=False, float_format="%.13g", lineterminator="\n")
    return new, z


if __name__ == "__main__":
    t, v = packet()
    if Path("sky.npz").exists():
        assert Path("orbits.csv").read_text() == (C / "orbits.csv").read_text()
        with np.load("sky.npz") as previous:
            assert set(previous.files) == set(v)
            for name, rows in v.items():
                np.testing.assert_allclose(rows, previous[name], rtol=0, atol=1.0e-7)
        print("The public archive matches the orbit and sky packets.")
