"""Fetch public comparison records. DR4 reader adapted from the 56 Persei study."""

from pathlib import Path
import requests, gzip, io, time, zipfile
import numpy as np, pandas as pd
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/tu-uma"
ESA = "https://gea.esac.esa.int/"
TARGET = "4022618712476736896"
STANDARDS = ["3238810137558836352", "1214075521005940224", "2348830516542653824"]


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
        ROOT / (str(name) + ".csv.gz"),
        index=False,
        float_format="%.16g",
        lineterminator="\n",
        compression={"method": "gzip", "mtime": 0},
    )


def group(name, sids):
    chunks = [sids[i : i + 8] for i in range(0, len(sids), 8)]
    with ThreadPoolExecutor(3) as ex:
        groups = list(ex.map(data, chunks))
    a = pd.concat(groups, ignore_index=True)
    x = compress(a)
    meta = a.groupby("source_id")[["ra0", "dec0"]].first()
    assert not x.duplicated(["source_id", "transit_id"]).any()
    d = x.merge(meta, on="source_id", validate="m:1")
    write(d, name)
    print(name, len(d), len(d[d.n >= 3]), len(d.source_id.unique()), flush=True)
    return d


def controls():
    q = "select source_id, best_classification, int_average_g, int_average_bp, int_average_rp from gaiadr4.vari_rrlyrae where int_average_g between 7 and 12"
    table = tap(q, cache("rlist", q, ".csv"))
    ids = table[table.best_classification == "RRab"].source_id.to_list()
    assert TARGET in ids
    q = (
        "select source_id,ra,dec,phot_g_mean_mag,bp_rp from gaiadr4.gaia_source where source_id in ("
        + ",".join(ids)
        + ")"
    )
    coords = tap(q, cache("rpos", q, ".csv"))
    print("missing positions", set(ids) - set(coords.source_id), flush=True)
    d = coords.merge(table, on="source_id", validate="one_to_one")
    a = d[d.source_id == TARGET].iloc[0]
    z = d[
        (d.source_id != TARGET) & (d.best_classification == a.best_classification)
    ].copy()
    alpha, beta = np.deg2rad(a.dec), np.deg2rad(z.dec)
    z["angle"] = np.rad2deg(
        np.arccos(
            np.clip(
                np.sin(alpha) * np.sin(beta)
                + np.cos(alpha) * np.cos(beta) * np.cos(np.deg2rad(z.ra - a.ra)),
                -1,
                1,
            )
        )
    )
    z["metric"] = (
        ((z.phot_g_mean_mag - a.phot_g_mean_mag) / 0.65) ** 2
        + ((z.bp_rp - a.bp_rp) / 0.28) ** 2
        + (z.angle / 80) ** 2
    )
    print(len(d), len(z), a.best_classification, flush=True)
    ref = z.dropna(subset=["metric"]).sort_values(["metric", "source_id"]).iloc[:64]
    assert len(ref) == 64 and TARGET not in set(ref.source_id)
    ref.to_csv(
        ROOT / "matches.csv", index=False, float_format="%.9g", lineterminator="\n"
    )
    group("controls", ref.source_id.tolist())


def additional():
    phot = data([TARGET], "EPOCH_PHOTOMETRY")
    assert (phot.g_n_obs >= 3).all() and (phot.g_flux > 0).all()
    out = phot[["transit_id"]].copy()
    out["relative"] = phot.g_flux / phot.g_flux.mean()
    out["bprp"] = phot.bp_mag - phot.rp_mag
    out["time"] = phot.g_obs_time + 55197.0
    rv = data([TARGET], "EPOCH_PARAMETERS_RVS_SINGLE")
    assert rv.rv_validity_flag.all()
    rv = rv[
        ["transit_id", "obs_time_rv", "radial_velocity", "radial_velocity_error"]
    ].copy()
    rv["rv_time"] = rv.obs_time_rv + 55197.0
    both = out.merge(
        rv.drop(columns="obs_time_rv"), on="transit_id", how="outer", validate="1:1"
    )
    assert len(both) == len(out)
    both.to_csv(
        ROOT / "variability.csv", index=False, float_format="%.13g", lineterminator="\n"
    )
    q = (
        "select source_id,parallax,parallax_error,pmra,pmdec,ruwe,ipd_frac_multi_peak,phot_g_mean_mag,bp_rp,radial_velocity,radial_velocity_error from gaiadr4.gaia_source where source_id="
        + TARGET
    )
    print(tap(q, cache("meta", q, ".csv")).to_string(index=False))
    for key in [
        "nss_two_body_orbit",
        "nss_two_body_orbit_supp",
        "nss_acceleration_astro",
        "nss_acceleration_astro_supp",
        "nss_non_linear_spectro",
        "nss_multiple_orbits",
        "nss_masses",
    ]:
        q = "select * from gaiadr4." + key + " where source_id=" + TARGET
        o = tap(q, cache(key, q, ".csv"))
        print(key, len(o))
        if len(o):
            print(o.dropna(axis=1).drop(columns="correlations").to_string(index=False))


if __name__ == "__main__":
    import sys

    for s in sys.argv[1:]:
        if s == "additional":
            additional()
        elif s == "standards":
            group(s, STANDARDS)
        elif s == "controls":
            controls()
        elif s == "target":
            group(s, [TARGET])
        else:
            raise ValueError(s)
