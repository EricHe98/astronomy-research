"""Independent Gaia epoch astrometry. Archive adapter adapted from the Gaia16aye study."""

import time, io, gzip, zipfile
import numpy as np
import requests
import pandas as pd
from obtain import C, ESA
from plates import S1, S2


def download(p, url, params, token, timeout=420):
    C.mkdir(parents=True, exist_ok=True)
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


def data(ids, kind="EPOCH_ASTROMETRY"):
    from hashlib import sha256

    code = kind + "_" + sha256(",".join(ids).encode()).hexdigest()[:20]
    p = download(
        C / (code + ".bin"),
        ESA + "data-server/data",
        {
            "RETRIEVAL_TYPE": kind,
            "ID": ",".join(ids),
            "RELEASE": "Gaia DR4",
            "FORMAT": "csv",
            "DATA_STRUCTURE": "DATAMODEL_GAIA",
            "VALID_DATA": "false",
        },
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


def vector(x):
    return np.asarray(str(x).strip("()").split(","), float)


def compact():
    from obtain import tap, FIELD
    from reduce import plane, LENS

    a = tap(FIELD).set_index("source_id")
    raw = data([S2, S1])
    out = []
    for row in raw.itertuples():
        y = vector(row.centroid_pos_al)
        err = vector(row.centroid_pos_error_al)
        t = vector(row.obs_time_tcb) / 86400e9 + 2455197.5
        theta = vector(row.scan_pos_angle)
        used = np.array(
            [i.strip() == "true" for i in row.used_by_agis_al.strip("()").split(",")]
        )
        ok = np.isfinite(y + err + theta + t) & (err > 0)
        ok[0] = False
        if ok.sum() < 3:
            continue
        angle = np.deg2rad(np.median(theta[ok]))
        c, s = np.cos(angle), np.sin(angle)
        p, q = row.parallax_factor_al, row.parallax_factor_ac
        pf = np.array([p * s - q * c, p * c + q * s])
        jd = np.median(t[ok]) + row.obs_time_bary_corr / 86400e9
        dt = (jd - 2451545) / 365.25 - 17.5
        d = a.loc[[row.source_id, LENS]]
        xy = (
            plane(d[["ra", "dec"]])
            + d[["pmra", "pmdec"]].values * dt
            + pf * d.parallax.values[:, None]
        )
        dr = xy[0] - xy[1]
        sep = np.linalg.norm(dr)
        defl = 8.144 * 0.12 * 767 * dr @ [s, c] / sep**2

        def centre(g):
            if g.sum() < 3:
                return [np.nan] * 2
            m = np.median(y[g])
            return m, 1.2533 * max(
                np.median(err[g]), 1.4826 * np.median(abs(y[g] - m))
            ) / np.sqrt(g.sum())

        out.append(
            [
                row.source_id,
                row.transit_id,
                jd,
                s,
                c,
                p,
                sep,
                defl,
                *centre(ok),
                *centre(ok & used),
                int(row.blended or row.multipeak),
                np.nanmedian(vector(row.colour_factor_al)[ok]),
                row.g_mag,
            ]
        )
    return pd.DataFrame(
        out, columns="sid tid jd s c p sep defl y err yu erru blend color g".split()
    ).sort_values("jd")
