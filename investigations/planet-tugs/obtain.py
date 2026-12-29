"""Fetch public comparison records. Data access adapted from the 51 Eri and DE CVn studies."""

from pathlib import Path
import requests, gzip, io, time, zipfile
import numpy as np, pandas as pd
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/planet-tugs"
ESA = "https://gea.esac.esa.int/"
TARGET = "6843672087120107264"
BENCH = "594989417312890368"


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
    q = """SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_astrometry
 FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON f.source_id=g.source_id
 WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',326.34174,-12.78335,30))
 AND g.phot_g_mean_mag BETWEEN 5.5 AND 7.8 AND g.bp_rp BETWEEN -0.4 AND 1.8"""
    full = tap(q, cache("field", q, ".csv"))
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
        ((z.phot_g_mean_mag - g.phot_g_mean_mag) / 0.45) ** 2
        + ((z.bp_rp - g.bp_rp) / 0.4) ** 2
        + (z.dist / 12) ** 2
    )
    assert len(z) >= 64
    print("field", len(full), len(z))
    return z.sort_values(["score", "source_id"]).iloc[:64]


def getcontrols():
    ids = pool().source_id.tolist()
    jobs = [ids[i : i + 8] for i in range(0, len(ids), 8)]
    with ThreadPoolExecutor(3) as ex:
        pieces = list(ex.map(data, jobs))
    return pd.concat(pieces, ignore_index=True)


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
        float_format="%.12g",
        lineterminator="\n",
        compression={"method": "gzip", "mtime": 0},
    )


def hgvalues():
    C.mkdir(parents=True, exist_ok=True)
    f = C / "hgca.tsv"
    if not f.exists():
        for server in [
            "vizier.cfa.harvard.edu",
            "vizier.idia.ac.za",
            "vizier.cds.unistra.fr",
        ]:
            try:
                r = requests.get(
                    "https://" + server + "/viz-bin/asu-tsv",
                    params={
                        "-source": "J/ApJS/254/42/catalog",
                        "-c": "326.34174 -12.78335",
                        "-c.rd": 17,
                        "-out.max": "10000",
                        "-out": "HIP,Gaia,RA_ICRS,DE_ICRS,pmRAhg,pmDEhg,e_pmRAhg,e_pmDEhg,EpochRAgaia,EpochDEgaia,EpochRAhip,EpochDEhip",
                    },
                    timeout=60,
                )
                r.raise_for_status()
                if b"6843672087120107264" in r.content:
                    f.write_bytes(r.content)
                    break
            except requests.RequestException as e:
                print(str(e)[:130])
    s = f.read_text(encoding="utf8")
    lines = [q for q in s.splitlines() if q.strip() and not q.startswith("#")]
    hg = pd.read_csv(
        io.StringIO("\n".join([lines[0]] + lines[3:])),
        sep="\t",
        dtype={"Gaia": str},
        skipinitialspace=True,
    )
    assert len(hg) < 10000
    return hg


def cross(ids, hg):
    # Check positions even for identical IDs. Propagate the Hipparcos-Gaia
    # match from the EDR3 epoch, requiring positional uniqueness.
    rows = []
    for r in ids.itertuples():
        sep = np.hypot(
            (hg.RA_ICRS - r.ra) * 3600 * np.cos(np.radians(r.dec))
            + 0.001 * hg.pmRAhg * (2017.5 - hg.EpochRAgaia),
            (hg.DE_ICRS - r.dec) * 3600 + 0.001 * hg.pmDEhg * (2017.5 - hg.EpochDEgaia),
        )
        m = hg[sep < 1.0]
        if len(m) != 1:
            print(r.source_id, len(m), sep.min())
            continue
        rows.append([r.source_id, *m.iloc[0].values])
    return pd.DataFrame(rows, columns=["source_id", *hg.columns])


def catalogs():
    h = hgvalues()
    hg = h[h.Gaia == TARGET]
    assert len(hg) == 1 and hg.iloc[0].HIP == 107412
    assert np.allclose(hg[["pmRAhg", "pmDEhg"]].values, [[94.225, 0.146]])
    cross(pool(), h).to_csv(ROOT / "baseline.csv", index=False, lineterminator="\n")
    for table in [
        "gaia_source",
        "nss_two_body_orbit",
        "nss_acceleration_astro",
        "nss_two_body_orbit_supp",
        "nss_acceleration_astro_supp",
        "nss_multiple_orbits",
        "nss_masses",
        "nss_non_linear_spectro",
        "rvs_two_body_orbit",
    ]:
        query = "select * from gaiadr4." + table + " where source_id=" + TARGET
        z = tap(query, cache(table, query, ".csv"))
        print(table, len(z))
        if table == "gaia_source":
            assert len(z) == 1 and np.isclose(z.ruwe.iloc[0], 2.42699)
            continue
        if table == "nss_acceleration_astro":
            assert list(z.solution_type) == ["JerkColour"]
            continue
        if table == "nss_two_body_orbit":
            from velocity import ALT

            assert list(z.solution_type) == ["OrbitalAlternative"]
            r = z.iloc[0]
            assert np.allclose(
                [*ALT[:5], ALT[6] * 365.25],
                [
                    r.semi_major_axis,
                    r.eccentricity,
                    r.inclination,
                    r.arg_periastron,
                    r.pos_ascending_node,
                    r.period,
                ],
            )
            assert np.isclose(r.t_periastron, 341.7337217)
            print(
                r[
                    [
                        "period",
                        "period_error",
                        "semi_major_axis",
                        "semi_major_axis_error",
                        "significance",
                    ]
                ]
            )
            continue
        assert z.empty


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("sample", choices=["calibrate", "host", "catalogs"])
    args = parser.parse_args()
    if args.sample == "catalogs":
        catalogs()
    elif args.sample == "calibrate":
        write(
            compress(pd.concat([data([BENCH]), getcontrols()], ignore_index=True)),
            "controls",
        )
    else:
        write(compress(data([TARGET])), "star")
