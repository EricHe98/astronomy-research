"""Fetch public comparison records. Data access adapted from the HD 206893 analysis."""

from pathlib import Path
import requests, gzip, io, time, zipfile
import numpy as np, pandas as pd
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/stripped-stars"
ESA = "https://gea.esac.esa.int/"
IDS = {
    "28 Cyg": "2059262344012317312",
    "V2119 Cyg": "2057982375009189632",
    "60 Cyg": "2163533670229171968",
    "HR 2142": "3018473985947646208",
    "HD 161306": "4164870026493734400",
    "7 Vul": "2017735817073815680",
}
CUT = 58120
TARGET = IDS["28 Cyg"]
BENCH = ["292069737612587648", "405987526029851264"]


def cache(tag, content, suffix):
    C.mkdir(exist_ok=True, parents=True)
    return C / (tag + "-" + sha256(content.encode()).hexdigest()[:20] + suffix)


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


def tap(q, p):
    if p.exists():
        return pd.read_csv(p, dtype={"source_id": str})
    base = "https://gea.esac.esa.int/tap-server/tap/"
    r = requests.post(
        base + "async",
        data={
            "REQUEST": "doQuery",
            "QUERY": q,
            "LANG": "ADQL",
            "FORMAT": "csv",
            "PHASE": "RUN",
        },
        allow_redirects=False,
        timeout=60,
    )
    r.raise_for_status()
    url = r.headers["Location"]
    for _ in range(100):
        phase = requests.get(url + "/phase", timeout=30)
        phase.raise_for_status()
        if phase.text.strip() == "COMPLETED":
            break
        if phase.text.strip() in ("ERROR", "ABORTED"):
            raise ValueError(requests.get(url + "/error").text[:1800])
        time.sleep(2)
    else:
        raise TimeoutError()
    d = requests.get(url + "/results/result", timeout=120)
    d.raise_for_status()
    if b"source_id" not in d.content[:500]:
        raise ValueError(d.text[:500])
    p.write_bytes(d.content)
    return pd.read_csv(p, dtype={"source_id": str})


def pool():
    q = """SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_astrometry
 FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON f.source_id=g.source_id
 WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',302.35675,36.83962,25))
 AND g.phot_g_mean_mag BETWEEN 4 AND 8.5 AND g.bp_rp BETWEEN -0.6 AND 1.8"""
    full = tap(q, cache("field", q, ".csv"))
    (g,) = full[full.source_id == TARGET].itertuples()
    z = full.loc[
        (full.source_id != TARGET)
        & (~full.source_id.isin(list(IDS.values()) + BENCH))
        & full.has_epoch_astrometry
    ].copy()
    a, b = np.radians(g.dec), np.radians(z.dec)
    z["dist"] = np.degrees(
        np.arccos(
            np.clip(
                np.sin(a) * np.sin(b)
                + np.cos(a) * np.cos(b) * np.cos(np.radians(z.ra - g.ra)),
                -1,
                1,
            )
        )
    )
    z["score"] = (
        ((z.phot_g_mean_mag - g.phot_g_mean_mag) / 0.45) ** 2
        + ((z.bp_rp - g.bp_rp) / 0.35) ** 2
        + (z.dist / 10) ** 2
    )
    assert len(z) >= 64
    print("field", len(full), len(z))
    return z.sort_values(["score", "source_id"]).iloc[:64]


def getcontrols():
    sample = pool()
    sample.to_csv(
        ROOT / "field.csv", index=False, float_format="%.9g", lineterminator="\n"
    )
    ids = sample.source_id.tolist()
    jobs = [ids[i : i + 8] for i in range(0, len(ids), 8)]
    with ThreadPoolExecutor(3) as ex:
        pieces = list(ex.map(data, jobs))
    return pd.concat(pieces, ignore_index=True)


def compress(d, split="all"):
    rows = []
    for r in d.itertuples():

        def v(x):
            a = vector(x)
            return a if a.size == 10 else np.full(10, np.nan)

        tcb = v(r.obs_time_tcb) / 86400e9 + 55197.0
        # Archive returns the entire series. Gate on time before parsing any positions.
        if split != "all" and (np.nanmedian(tcb) >= CUT) != (split == "late"):
            continue
        angle = v(r.scan_pos_angle)
        y = v(r.centroid_pos_al)
        err = v(r.centroid_pos_error_al)
        f = v(r.ccd_proc_flags)
        col = v(r.colour_factor_al)
        valid = np.isfinite(
            y + err + angle + tcb + r.parallax_factor_al + r.obs_time_bary_corr
        ) & (err > 0)
        valid[0] = False
        # Explicit sensitivity to retaining AF measurements with processing flags.
        mask = valid & (np.mod(f, 16) == 0)
        agis = np.array(
            [
                z.strip().lower() == "true"
                for z in str(r.used_by_agis_al).strip("()").split(",")
            ]
        )
        j = valid & agis if agis.size == 10 else np.zeros(10, bool)
        row = dict(
            source_id=r.source_id,
            transit_id=r.transit_id,
            n=int(mask.sum()),
            finite=int(valid.sum()),
            agis=int(j.sum()),
            blend=int(r.multipeak or r.blended),
            g=r.g_mag,
        )
        if valid.sum() >= 3:
            use = mask if mask.sum() >= 3 else valid

            def med(a):
                return np.median(a[use])

            t = med(tcb) + r.obs_time_bary_corr / 86400e9
            mjd = (
                t - 1.550519768e-8 * (t + 2400000.5 - 2443144.5003725) - 6.55e-5 / 86400
            )
            row.update(
                mjd=mjd,
                angle=med(angle),
                par=r.parallax_factor_al,
                color=med(col),
                gate=med(v(r.gates)),
                al=med(y),
                all_al=np.median(y[valid]),
                agis_al=np.median(y[j]) if j.sum() >= 3 else np.nan,
                err=1.253314
                * max(med(err), 1.4826 * med(abs(y - med(y))))
                / np.sqrt(use.sum()),
            )
        rows.append(row)
    a = (
        pd.DataFrame(rows)
        .sort_values(["source_id", "mjd", "transit_id"], na_position="last")
        .reset_index(drop=True)
    )
    assert not a.duplicated(["source_id", "transit_id"]).any()
    return a


def write(df, name):
    df.to_csv(
        ROOT / (name + ".csv.gz"),
        index=False,
        float_format="%.12g",
        lineterminator="\n",
        compression={"method": "gzip", "mtime": 0},
    )


def fetch(part):
    if part == "bench":
        d = compress(data(BENCH))
    elif part == "controls":
        d = compress(getcontrols())
    elif part in ("early", "late"):
        raw = pd.concat([data([star]) for star in IDS.values()], ignore_index=True)
        d = compress(raw, part)
        keep = d.mjd.dropna()
        assert ((keep >= CUT) == (part == "late")).all()
    else:
        raise KeyError(part)
    write(d, part)
    print(part, len(d), d.source_id.nunique(), len(d[d.n >= 3]))
    if part != "controls":
        print(
            d.groupby("source_id").agg(
                total=("n", "size"), good=("n", lambda x: (x >= 3).sum())
            )
        )


if __name__ == "__main__":
    import sys

    for part in sys.argv[1:]:
        fetch(part)


def light():
    p = data([TARGET], "EPOCH_PHOTOMETRY")
    p[
        ["transit_id", "g_obs_time", "g_mag", "bp_mag", "rp_mag", "transit_proc_flags"]
    ].sort_values("g_obs_time").to_csv(
        ROOT / "light.csv", index=False, float_format="%.10g", lineterminator="\n"
    )


TABLES = [
    "nss_two_body_orbit",
    "nss_two_body_orbit_supp",
    "nss_masses",
    "nss_masses_supp",
    "nss_acceleration_astro",
    "nss_acceleration_astro_supp",
    "nss_multiple_orbits",
    "rvs_two_body_orbit",
    "nss_non_linear_spectro",
]


def catalog():
    # Snapshot of the tables used for prior comparisons, including supplementary.
    rows = []
    for table in ["gaia_source"] + TABLES:
        fields = (
            "source_id,phot_g_mean_mag,bp_rp,ruwe,parallax,parallax_error,tentative_parallax_bias,astrometric_params"
            if table == "gaia_source"
            else "*"
        )
        q = f"SELECT {fields} FROM gaiadr4.{table} WHERE source_id IN ({','.join(IDS.values())})"
        a = tap(q, cache("catalog", q, ".csv"))
        if table == "gaia_source":
            assert set(a.source_id) == set(IDS.values())
        if len(a):
            rows.append(a.copy().assign(table=table))
    prior = pd.concat(rows, ignore_index=True)
    keep = "table source_id solution_type tentative_parallax_bias astrometric_params phot_g_mean_mag bp_rp ruwe parallax parallax_error period period_error inclination inclination_error pos_ascending_node pos_ascending_node_error eccentricity eccentricity_error semi_major_axis semi_major_axis_error m1 m2_lower m2_upper fluxratio_lower fluxratio_upper significance gof".split()
    prior[keep].sort_values(["source_id", "table"]).to_csv(
        ROOT / "gaia.csv", index=False, float_format="%.10g", lineterminator="\n"
    )
