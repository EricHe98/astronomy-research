from obtain import requests, C
import io, zipfile
import pandas as pd

TARGET = "2130088038314195200"


def data(kind, star=TARGET):
    url = "https://gea.esac.esa.int/data-server/data"
    params = dict(
        ID=star,
        RETRIEVAL_TYPE=kind,
        RELEASE="Gaia DR4",
        FORMAT="csv",
        DATA_STRUCTURE="DATAMODEL_GAIA",
        VALID_DATA="false",
    )
    p = C / (star + kind + ".bin")
    if not p.exists():
        r = requests.get(url, params=params, timeout=110)
        if not r.ok:
            print(r.status_code, r.content[:240])
        r.raise_for_status()
        assert (
            r.content.startswith(b"PK") or b"source_id" in r.content[:800]
        ), r.content[:200]
        p.write_bytes(r.content)
    b = p.read_bytes()
    if b.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(b)) as f:
            b = f.read(f.namelist()[0])
    d = pd.read_csv(
        io.BytesIO(b), comment="#", dtype={"source_id": str, "transit_id": str}
    )
    assert set(d.source_id) == {star}
    return d


import numpy as np


def vec(raw):
    x = str(raw).strip("()").split(",")
    return (
        np.array([float(s.strip().lower().replace("null", "nan")) for s in x])
        if len(x) == 10
        else np.full(10, np.nan)
    )


def compress(s):
    rows = []
    for a in s.itertuples():
        t = vec(a.obs_time_tcb) / 86400e9 + 55197.5 + a.obs_time_bary_corr / 86400e9
        g = vec(a.gates)
        theta = vec(a.scan_pos_angle)
        e = vec(a.centroid_pos_error_al)
        y = vec(a.centroid_pos_al)
        f = vec(a.ccd_proc_flags)
        col = vec(a.colour_factor_al)
        valid = np.isfinite(y + e + t + theta + a.parallax_factor_al) & (e > 0)
        valid[0] = False
        use = valid & ((f % 16) == 0)
        agis = np.array(
            [
                z.strip().lower() == "true"
                for z in str(a.used_by_agis_al).strip("()").split(",")
            ]
        )
        agis = agis & valid if len(agis) == 10 else np.zeros(10, bool)
        row = dict(
            transit_id=a.transit_id,
            n=use.sum(),
            nvalid=valid.sum(),
            nagis=agis.sum(),
            blend=a.multipeak or a.blended,
            mag=a.g_mag,
            par=a.parallax_factor_al,
        )
        if use.sum():

            def med(x):
                return np.median(x[use])

            row.update(
                t=med(t),
                gate=med(g),
                theta=med(theta),
                al=med(y),
                all_al=np.median(y[valid]),
                agis_al=np.median(y[agis]) if agis.sum() else np.nan,
                color=med(col),
                err=1.2533
                * max(med(e), 1.4826 * med(abs(y - med(y))))
                / np.sqrt(use.sum()),
            )
        rows.append(row)
    return pd.DataFrame(rows)


def prepare():
    d = compress(data("EPOCH_ASTROMETRY"))
    b = compress(data("EPOCH_ASTROMETRY", "1220110705972528512"))
    b.to_csv("standard.csv", index=False, float_format="%.15g", lineterminator="\n")
    p = data("EPOCH_PHOTOMETRY")
    r = data("EPOCH_PARAMETERS_RVS_SINGLE")
    d = d.merge(
        p[
            [
                "transit_id",
                "g_n_obs",
                "g_obs_time",
                "g_mag",
                "bp_mag",
                "rp_mag",
                "transit_proc_flags",
            ]
        ],
        on="transit_id",
        how="outer",
        validate="1:1",
    )
    d = d.merge(
        r[
            [
                "transit_id",
                "rv_validity_flag",
                "obs_time_rv",
                "radial_velocity",
                "radial_velocity_error",
                "rv_outlier_probability",
                "emission_lines",
                "rv_assumed_sb2",
                "grvs_mag",
            ]
        ],
        on="transit_id",
        how="outer",
        validate="1:1",
    )
    d.sort_values("t", inplace=True)
    d.to_csv("visits.csv", index=False, float_format="%.15g", lineterminator="\n")
    return d


import requests, time


def dr(q):
    b = "https://gea.esac.esa.int/tap-server/tap/"
    r = requests.post(
        b + "async",
        data=dict(REQUEST="doQuery", QUERY=q, LANG="ADQL", FORMAT="csv", PHASE="RUN"),
        allow_redirects=False,
        timeout=44,
    )
    if not r.ok:
        print(r.status_code, r.text[:220])
        return ""
    u = r.headers["Location"]
    for _ in range(65):
        p = requests.get(u + "/phase", timeout=20)
        if p.text.strip() == "COMPLETED":
            break
        if p.text.strip() in ("ERROR", "ABORTED"):
            return requests.get(u + "/error").text[:550]
        time.sleep(1.7)
    else:
        return "time out"
    z = requests.get(u + "/results/result", timeout=90)
    return z.text


QUERY = "select v.source_id,v.model_g_mean_mag as g,s.bp_rp,s.parallax,s.astrometric_matched_transits as nt from gaiadr4.vari_long_period_variable as v join gaiadr4.gaia_source as s on v.source_id=s.source_id where v.model_g_mean_mag between 4.4 and 6.1 and s.bp_rp between 3 and 6.2 and s.parallax between 1.5 and 10 and s.astrometric_matched_transits>=55"


def matches():
    from concurrent.futures import ThreadPoolExecutor

    p = C / "sample.tmp"
    if not p.exists():
        raw = dr(QUERY)
        assert raw.startswith("source_id")
        p.write_text(raw, encoding="utf8")
    z = pd.read_csv(p, dtype={"source_id": str})
    assert (z.source_id == TARGET).sum() == 1
    print("Query rows", len(z))
    z = z[z.source_id != TARGET].copy()
    z["D"] = (
        ((z.g - 5.24) / 0.5) ** 2
        + ((z.bp_rp - 4.55) / 1) ** 2
        + (np.log(z.parallax / 4.63) / 0.6) ** 2
        + ((z.nt - 74) / 40) ** 2
    )
    z = z.sort_values(["D", "source_id"]).head(32)

    def one(star):
        out = compress(data("EPOCH_ASTROMETRY", star))
        out["source_id"] = star
        return out[
            ["source_id", "transit_id", "t", "theta", "par", "al", "n", "err", "gate"]
        ]

    with ThreadPoolExecutor(3) as pool:
        led = pd.concat(pool.map(one, z.source_id), ignore_index=True)
    led = led.merge(z, on="source_id", validate="m:1")
    led.to_csv(
        "comparison.csv.gz",
        index=False,
        compression={"method": "gzip", "mtime": 0},
        float_format="%.13g",
        lineterminator="\n",
    )
    print(len(led), led.groupby("source_id").n.size().describe())
