"""Fetch public comparison records. Data access adapted from the HD 206893 and Kepler-34 studies."""

from pathlib import Path
import re, requests, gzip, io, time, zipfile
import numpy as np, pandas as pd
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/red-nova-clock"
ESA = "https://gea.esac.esa.int/"
TARGET = "2128318232616057856"
BENCH = "5870569352746779008"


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
    p.write_bytes(d.content)
    return pd.read_csv(p, dtype={"source_id": str})


def pool():
    q = """SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp
 FROM gaiadr4.gaia_source AS g
 WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',292.31646,46.62218,1.2))
 AND g.phot_g_mean_mag BETWEEN 11.9 AND 12.7 AND g.bp_rp BETWEEN 0 AND 2.4"""
    full = tap(q, cache("field", q, ".csv"))
    ids = ",".join(full.source_id)
    assert len(full) < 5000
    q = f"SELECT source_id,has_epoch_astrometry FROM gaiadr4.all_source_flags WHERE source_id IN ({ids})"
    full = full.merge(
        tap(q, cache("flags", q, ".csv")), on="source_id", validate="one_to_one"
    )
    (g,) = full[full.source_id == TARGET].itertuples()
    z = full.loc[
        (full.source_id != TARGET) & (full.has_epoch_astrometry == True)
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
        ((z.phot_g_mean_mag - g.phot_g_mean_mag) / 0.22) ** 2
        + ((z.bp_rp - g.bp_rp) / 0.2) ** 2
        + (z.dist / 1) ** 2
    )
    assert len(z) >= 64
    print("field", len(full), len(z))
    return z.sort_values(["score", "source_id"]).iloc[:64]


def getcontrols():
    ids = pool().source_id.tolist()
    jobs = [ids[i : i + 8] for i in range(0, len(ids), 8)]
    with ThreadPoolExecutor(3) as ex:
        pieces = list(ex.map(data, jobs))
    return compress(pd.concat(pieces, ignore_index=True)).merge(
        pool()[["source_id", "phot_g_mean_mag", "bp_rp", "dist"]],
        on="source_id",
        validate="many_to_one",
    )


def compress(d):
    rows = []
    for r in d.itertuples():

        def v(x):
            a = vector(x)
            return a if a.size == 10 else np.full(10, np.nan)

        tcb = v(r.obs_time_tcb) / 86400e9 + 55197.0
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
        float_format="%.15g" if name == "asas" else "%.12g",
        lineterminator="\n",
        compression={"method": "gzip", "mtime": 0},
    )


def gaia(benchmark=True):
    if benchmark:
        write(compress(data([BENCH])), "benchmark")
        write(getcontrols(), "controls")
    else:
        write(compress(data([TARGET])), "target")


CACHE = C
KIC = 9832227
TIC = 63205800
SECTORS = (14, 15, 40, 41, 54, 55)
STSCI = "https://archive.stsci.edu/missions/"


def inventory(kepler):

    if kepler:
        tic = f"{KIC:09d}"
        url = STSCI + f"kepler/lightcurves/{tic[:4]}/{tic}/"
        html = requests.get(url, timeout=40)
        html.raise_for_status()
        files = sorted(set(re.findall(rf'href="(kplr{tic}-\d+_llc.fits)"', html.text)))
        assert len(files) == 18, files
        return [url + k for k in files]

    import json

    f = [
        dict(paramName="target_name", values=[str(TIC)]),
        dict(paramName="obs_collection", values=["TESS"]),
        dict(paramName="dataproduct_type", values=["timeseries"]),
    ]
    query = dict(
        service="Mast.Caom.Filtered",
        params=dict(
            columns="obsid,t_min,t_max,provenance_name,sequence_number,t_exptime,target_name,obs_id,s_ra,s_dec",
            filters=f,
        ),
        format="json",
        pagesize=1000,
        page=1,
    )
    r = requests.get(
        "https://mast.stsci.edu/api/v0/invoke",
        params=dict(request=json.dumps(query)),
        timeout=90,
    )
    r.raise_for_status()
    out = {}
    for x in r.json()["data"]:
        sec = x["sequence_number"]
        if (
            x["provenance_name"] != "SPOC"
            or sec not in SECTORS
            or x["t_exptime"] != 120
        ):
            continue
        obs = x["obs_id"]
        tic = f"{TIC:016d}"
        if not re.fullmatch(rf"tess\d+-s{sec:04d}-{tic}-\d+-s", obs):
            continue
        assert sec not in out
        out[sec] = (
            STSCI
            + f"tess/tid/s{sec:04d}/"
            + "/".join(tic[j : j + 4] for j in range(0, 16, 4))
            + "/"
            + obs
            + "_lc.fits"
        )
    assert sorted(out) == list(SECTORS), out
    return [out[k] for k in sorted(out)]


def fitsfile(url):
    from astropy.io import fits

    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / url.split("/")[-1]
    if path.is_file():
        return path
    alt = (
        "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:"
        + ("TESS" if "/tess/" in url else "Kepler")
        + ":url/missions/"
        + url.split("/missions/")[-1]
    )
    if "/hlsps/qlp/" in url:
        alt = (
            "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/qlp/"
            + url.split("/hlsps/qlp/")[1]
        )
    errors = []
    for u in (url, alt, url):
        try:
            r = requests.get(u, timeout=(12, 80))
            r.raise_for_status()
            assert r.content.startswith(b"SIMPLE") and len(r.content) % 2880 == 0
            with fits.HDUList.fromstring(r.content) as hd:
                assert len(hd[1].data) > 0
            path.write_bytes(r.content)
            return path
        except Exception as e:
            errors.append(str(e)[:120])
            time.sleep(1)
    raise RuntimeError((path, errors))


def photometry(name):
    from astropy.io import fits

    kepler = name == "kepler"
    urls = inventory(kepler)
    if not kepler:
        for sec in (74, 75, 81, 82):
            tic = f"{TIC:016d}"
            urls.append(
                "https://archive.stsci.edu/hlsps/qlp/"
                + f"s{sec:04d}/"
                + "/".join(tic[j : j + 4] for j in range(0, 16, 4))
                + "/"
                + f"hlsp_qlp_tess_ffi_s{sec:04d}-{tic}_tess_v{2 if sec<80 else 1:02d}_llc.fits"
            )
    rows = []
    out = []
    with ThreadPoolExecutor(3) as ex:
        for path in ex.map(fitsfile, urls):
            with fits.open(path) as h:
                hdr = h[0].header
                data = h[1].data
                assert int(hdr["KEPLERID" if kepler else "TICID"]) == (
                    KIC if kepler else TIC
                )
                sec = hdr["QUARTER" if kepler else "SECTOR"]
                head = h[1].header
                assert head["TIMESYS"] == "TDB" and head.get("TIMEPIXR", 0.5) == 0.5
                ref = head.get("BJDREFI", 2454833 if kepler else 2457000)
                assert ref == (2454833 if kepler else 2457000)
                t = (
                    data["TIME"].astype(float)
                    + (ref - 2455000)
                    + head.get("BJDREFF", 0.0)
                )
                f = data["SAP_FLUX"].astype(float)
                q = data["SAP_QUALITY" if kepler else "QUALITY"]
                good = np.isfinite(t + f) & (q == 0)
                f = f[good]
                t = t[good]
                assert len(f) > 200 and np.median(f) > 0
                v = np.round(1.0e6 * (f / np.median(f) - 1)).astype(np.int32)
                rows.append(
                    [
                        path.name,
                        sec,
                        len(data),
                        len(f),
                        np.min(t),
                        np.max(t),
                        sha256(path.read_bytes()).hexdigest(),
                    ]
                )
                out.append(np.c_[t, v, np.full(len(f), sec)])
    return rows, np.vstack(out)


def save_light(name):
    rows, out = photometry(name)
    np.savez_compressed(
        ROOT / (name + ".npz"),
        t=np.rint(out[:, 0] * 1.0e7).astype(np.int64),
        ppm=out[:, 1].astype(np.int32),
        id=out[:, 2].astype(np.int16),
    )
    return rows


def ground():
    url = "https://asassn-v3.ifa.hawaii.edu/v3/stars/"
    p = download(
        C / "asas.csv",
        url + "35358540/lc",
        dict(band="all", cols="lean", rows="all", aperture="default", format="csv"),
        b"# ",
    )
    assert '"star_id":35358540' in p.read_text(encoding="utf8")
    d = pd.read_csv(p, comment="#")
    assert d.bjd.is_unique
    return d


def extras():
    ast = data([TARGET], "EPOCH_PARAMETERS_RVS_SINGLE")
    sp = data([TARGET], "EPOCH_SPECTRUM_RVS")
    z = ast.merge(
        sp, on=["source_id", "transit_id"], validate="one_to_one", suffixes=("", "_s")
    )
    assert len(z) == len(ast) == len(sp) == 36
    assert np.max(abs(z.obs_time_rv - z.obs_time_rv_s)) < 1e-6
    cols = "transit_id obs_time_rv rv_validity_flag radial_velocity radial_velocity_error expected_sig_to_noise combined_ccds is_contaminated".split()
    z[cols].sort_values("obs_time_rv").to_csv(
        ROOT / "rvs.csv", index=False, lineterminator="\n"
    )
    for tab in [
        "nss_two_body_orbit",
        "nss_masses",
        "nss_two_body_orbit_supp",
        "nss_masses_supp",
        "nss_multiple_orbits",
        "nss_acceleration_astro",
        "rvs_two_body_orbit",
    ]:
        q = f"SELECT * FROM gaiadr4.{tab} WHERE source_id={TARGET}"
        df = tap(q, cache(tab, q, ".csv"))
        if not len(df):
            continue
        assert len(df) == 1 and tab in ["nss_two_body_orbit", "nss_masses"]
        df.dropna(axis=1).to_csv(
            ROOT / (tab + ".csv"), index=False, lineterminator="\n"
        )
    write(ground()[["bjd", "camera", "quality", "band", "flux", "flux_err"]], "asas")


if __name__ == "__main__":
    gaia()
    gaia(False)
    extras()
    frames = save_light("kepler") + save_light("tess")
    pd.DataFrame(
        frames, columns="file segment raw used first last sha256".split()
    ).to_csv(ROOT / "frames.csv", index=False, lineterminator="\n")
