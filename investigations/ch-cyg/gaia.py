from obtain import C
import requests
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
        # Public part of Gaia DR4 NSS supplementary AstroFlagFilter, section 11.1.3.4.
        k = np.arange(10)
        allowed = np.isin(f, [0, 8192]) | (
            (g == 4) & (((k == 1) & np.isin(f, [9024, 9040])) | ((k >= 2) & (f == 832)))
        )
        supp = valid & allowed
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
            nsupp=supp.sum(),
            supp_al=np.median(y[supp]) if supp.any() else np.nan,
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


def hipparcos(path=None):
    import zipfile, hashlib

    if path is None:
        path = C / "hip.zip"
        if not path.exists():
            u = "https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true"
            with requests.get(u, stream=True, timeout=(30, 300)) as r:
                r.raise_for_status()
                with path.open("wb") as f:
                    for piece in r.iter_content(524288):
                        f.write(piece)
    with path.open("rb") as f:
        assert (
            hashlib.file_digest(f, "sha256").hexdigest()
            == "db850403b396ebfa493a5f457530edfac2c2fab33ad2c8795eb70c0e5a828b59"
        )
    with zipfile.ZipFile(path) as z:
        a = z.read("ResRec_JavaTool_2014/H095/H095413.d").decode().splitlines()
    assert a[6].split()[1:6] == ["95413", "95098", "99", "1", "5"]
    h = pd.read_csv(
        io.StringIO("\n".join(a[13:])),
        sep=r"\s+",
        names="rev age par east north res err".split(),
    )
    assert len(h) == 99 and (h.err > 0).all()
    h.to_csv("hip.csv", index=False, lineterminator="\n")


def rebuild():
    """Replay the online extraction in a temporary folder, comparing to the committed tables."""
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from contextlib import chdir
    import shutil
    from obtain import get, kitt_peak
    from extract import solve

    root = Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp, chdir(tmp):
        for star in ["egand", "tcrb", "chcyg"]:
            get(star)
            solve(star)
            shutil.copy(C / (star + ".csv"), star + ".csv")
        kitt_peak()
        shutil.copy(C / "infrared.csv", "infrared.csv")
        prepare()
        matches()
        hipparcos()
        for name in [
            "egand.csv",
            "tcrb.csv",
            "chcyg.csv",
            "infrared.csv",
            "standard.csv",
            "visits.csv",
            "comparison.csv.gz",
            "hip.csv",
        ]:

            def table(path):
                a = pd.read_csv(path, dtype={"source_id": str, "transit_id": str})
                if "transit_id" in a:
                    a = a.sort_values("transit_id").reset_index(drop=True)
                return a

            a, b = table(root / name), table(name)
            pd.testing.assert_frame_equal(
                a, b, check_exact=False, atol=1e-6, rtol=1e-11
            )
            print("matched", name, len(a))


if __name__ == "__main__":
    rebuild()
