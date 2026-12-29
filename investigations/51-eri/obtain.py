"""Public metadata and scans. Download to the ignored cache only."""

import gzip
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/eri")

ESA = "https://gea.esac.esa.int/"
TARGET = "3205095125321700480"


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


def compact(d, blind=False):
    """Turn AF samples into a single astrometric visit. Do not use AGIS
    membership as a selection on the size of the displacement.
    """
    out = []
    lost = []
    assert d.transit_id.is_unique
    for row in d.itertuples():
        t = vector(row.obs_time_tcb) / 86400e9 + 5197.5
        theta = vector(row.scan_pos_angle)
        p, ac = row.parallax_factor_al, row.parallax_factor_ac
        ok = np.isfinite(t + theta + p + ac + row.obs_time_bary_corr)
        ok[0] = False
        if not blind:
            y = vector(row.centroid_pos_al)
            e = vector(row.centroid_pos_error_al)
            ok &= np.isfinite(y + e) & (e > 0)
        if ok.sum() < 3:
            lost.append(row.transit_id)
            continue
        ang = np.deg2rad(np.median(theta[ok]))
        c, s = np.cos(ang), np.sin(ang)
        sat = -np.array([[c, s], [s, -c]]) @ [p, ac]
        tc = np.median(t[ok])
        bjd = tc + row.obs_time_bary_corr / 86400e9
        record = [bjd, tc, *sat, c, s, p]
        if not blind:

            def center(k, y=y, e=e):
                value = np.median(y[k])
                sigma = max(np.median(e[k]), np.median(abs(y[k] - value)) * 1.4826)
                return value, 1.2533 * sigma / np.sqrt(k.sum())

            used = (
                np.array(
                    [
                        i.strip() == "true"
                        for i in row.used_by_agis_al.strip("()").split(",")
                    ]
                )
                & ok
            )
            record.extend(
                [
                    *center(ok),
                    ok.sum(),
                    used.sum(),
                    *(center(used) if used.sum() >= 3 else [0, 0]),
                    int(row.blended or row.multipeak),
                    np.median(vector(row.gates)[ok]),
                    np.nanmedian(vector(row.colour_factor_al)[ok]),
                    row.g_class,
                ]
            )
        out.append((row.transit_id, record))
    out.sort(key=lambda item: item[1][0])
    return np.array([r[1] for r in out], float), [r[0] for r in out], lost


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


QUERY = "select g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,g.astrometric_matched_transits,f.has_epoch_astrometry\nfrom gaiadr4.gaia_source g join gaiadr4.all_source_flags f on f.source_id=g.source_id\nwhere (g.phot_g_mean_mag between 4.6 and 5.85 and g.bp_rp between 0.08 and 0.78)\nor g.source_id in (1457486023639239296,2074815898041643520) or\n(g.phot_g_mean_mag<7 and 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',84.29,-80.47,0.09)))"

BENCH = ["4623036865373793408", "1457486023639239296"]
CUT = 7936.875


def pool():
    d = tap(QUERY, C / "field.csv")
    assert len(d) == 905
    g = d[d.source_id.eq(TARGET)].iloc[0]
    f = d[d.has_epoch_astrometry & ~d.source_id.isin([TARGET, *BENCH])].copy()
    ra, dec = np.deg2rad(f.ra), np.deg2rad(f.dec)
    tilt = np.deg2rad(23.439)
    lat = np.rad2deg(
        np.arcsin(np.cos(tilt) * np.sin(dec) - np.sin(tilt) * np.cos(dec) * np.sin(ra))
    )
    f["selection"] = (
        ((f.phot_g_mean_mag - g.phot_g_mean_mag) / 0.13) ** 2
        + ((f.bp_rp - g.bp_rp) / 0.15) ** 2
        + ((abs(lat) - 24) / 28) ** 2
    )
    return f.sort_values(["selection", "source_id"]).head(48)


def controls():
    from concurrent.futures import ThreadPoolExecutor

    sample = pool()
    names = sample.source_id.tolist()
    groups = [[i] for i in BENCH] + [names[k : k + 4] for k in range(0, 48, 4)]
    with ThreadPoolExecutor(4) as ex:
        blocks = list(ex.map(data, groups))
    raw = pd.concat(blocks, ignore_index=True)
    vals = {
        "roster": np.array(BENCH + names),
        "selection": sample[
            ["ra", "dec", "phot_g_mean_mag", "bp_rp", "selection"]
        ].to_numpy(),
    }
    for i, sid in enumerate(BENCH + names):
        a, _, lost = compact(raw[raw.source_id == sid])
        vals["a" + str(i)] = a
        vals["loss" + str(i)] = len(lost)
        print(i, sid, len(a), len(lost), flush=True)
    np.savez_compressed("stars.npz", **vals)


def geometry():
    """Archive times, parallax and scan directions. Never read position vectors here."""
    a, k, lost = compact(data([TARGET]), blind=True)
    np.savez_compressed(
        "design.npz", a=a, keys=np.array(k), missing=np.array(sorted(lost))
    )


def release(early=True):
    d = np.load("design.npz", allow_pickle=False)
    chosen = (d["a"][:, 0] < CUT) == early
    keys = d["keys"][chosen]
    raw = data([TARGET])
    a, k, missing = compact(raw[raw.transit_id.isin(keys)])
    labels = [
        "jd_tcb",
        "scan_n",
        "scan_e",
        "parallax_factor",
        "along_scan",
        "error",
        "n_af",
        "n_agis",
        "pos_agis",
        "err_agis",
        "flag",
        "gate",
        "colour",
        "class",
    ]
    tab = pd.DataFrame(a[:, [0, 4, 5, 6, *range(7, 17)]], columns=labels)
    tab.insert(0, "transit_id", k)
    print("excluded", missing, "visits", tab.shape)
    tab.to_csv(
        "early.csv" if early else "late.csv",
        index=False,
        lineterminator="\n",
        float_format="%.15g",
    )


def hgca():
    u = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    f = C / "hgca.tsv"
    roster = [TARGET] + pool().source_id.to_list()
    cols = "HIP,Gaia,RA_ICRS,DE_ICRS,pmRAhg,pmDEhg,e_pmRAhg,e_pmDEhg,EpochRAgaia,EpochDEgaia,EpochRAhip,EpochDEhip,dpmRA,dpmDE"
    if not f.exists():
        params = {
            "-source": "J/ApJS/254/42",
            "-out": cols,
            "Gaia": ",".join(roster),
            "-out.max": 100,
        }
        r = requests.get(u, params=params, timeout=(15, 45))
        r.raise_for_status()
        assert b"3205095125321700480" in r.content and b"pmRAhg" in r.content
        f.write_bytes(r.content)
    tab = pd.read_csv(
        f, sep="\t", comment="#", dtype={"Gaia": str}, skipinitialspace=True
    )
    tab = tab[tab.Gaia.isin(roster)].copy()
    assert tab.Gaia.is_unique and TARGET in tab.Gaia.values
    return tab


# Verification inputs for the post-search checks.
SPOC = [
    "tess2018319095959-s0005-0000000298810162-0125-s_lc.fits",
    "tess2020324010417-s0032-0000000298810162-0200-s_lc.fits",
    "tess2025312202959-s0098-0000000298810162-0298-s_lc.fits",
    "tess2026304202459-s0110-0000000298810162-0312-s_lc.fits",
]


def tess():
    from hashlib import sha256

    from astropy.io import fits
    from astropy.time import Time

    arrays = {}
    for file, sector in zip(SPOC, [5, 32, 98, 110], strict=True):
        url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{sector:04d}/0000/0002/9881/0162/{file}"
        path = download(C.parent / file, url, {}, b"SIMPLE")
        with fits.open(path) as f:
            assert f[0].header["TICID"] == 298810162 and f[0].header["SECTOR"] == sector
            x = f[1].data
            assert f[1].header["TIMESYS"] == "TDB" and f[1].header["BJDREFI"] == 2457000
            good = (x.QUALITY == 0) & np.isfinite(x.TIME + x.PDCSAP_FLUX + x.SAP_FLUX)
            t = (
                Time(x.TIME[good], 2457000.0, format="jd", scale="tdb").tcb.jd
                - 2455197.5
            )
            y = np.c_[x.PDCSAP_FLUX[good], x.SAP_FLUX[good]].astype(float)
            y = (y / np.median(y, axis=0) - 1) * 1.0e3
            # Preserve the time-domain waves while reducing two-minute data
            # to half-hour cells. No interpolation across gaps.
            _, k = np.unique(np.floor(t * 48), return_inverse=True)
            counts = np.bincount(k)
            x0 = np.c_[t, y]
            val = np.column_stack([np.bincount(k, weights=u) / counts for u in x0.T])
            digest = sha256(x0.astype("<f8").tobytes()).hexdigest()
            arrays[f"s{sector}"] = np.c_[val.round(7), counts]
            arrays[f"raw{sector}"] = np.array([str(len(good)), str(sum(good)), digest])
    return arrays


def individual_af(d):
    """AF time, scan angle, centroid, error, colour factor, AGIS inclusion.
    The first index points at the retained visit ordered by time.
    """
    ids=compact(d)[1]
    rows=[]
    for i,m in enumerate(d.set_index('transit_id').loc[ids].itertuples()):
        used=np.array([x.strip()=='true' for x in m.used_by_agis_al.strip('()').split(',')])
        t=vector(m.obs_time_tcb)/86400e9+5197.5+m.obs_time_bary_corr/86400e9
        raw=np.c_[np.repeat(i,len(t)),t,vector(m.scan_pos_angle),vector(m.centroid_pos_al),
                  vector(m.centroid_pos_error_al),vector(m.colour_factor_al),used]
        ok=np.isfinite(raw).all(1)&(raw[:,4]>0)
        ok[0]=False
        rows.append(raw[ok])
    return np.vstack(rows)


def supplemental():
    h = hgca().set_index("Gaia")
    names = [TARGET] + pool().source_id.to_list()
    cols = ["pmRAhg", "pmDEhg", "e_pmRAhg", "e_pmDEhg"]
    arrays = {"hg": h.reindex(names)[cols].to_numpy(float), "hg_names": np.array(names)}
    d = data([TARGET], "EPOCH_PARAMETERS_RVS_SINGLE").sort_values("obs_time_rv")
    z = data([TARGET], "EPOCH_SPECTRUM_RVS").set_index("transit_id").loc[d.transit_id]
    assert len(d) == 53 and d.transit_id.is_unique and d.rv_validity_flag.all()
    assert np.allclose(z.obs_time_rv, d.obs_time_rv) and not z.is_contaminated.any()
    assert (z.combined_ccds == 3).all() and not z.deblended_ccds.any()
    arrays["rv_id"] = d.transit_id.to_numpy(str)
    arrays["rv"] = d[
        [
            "obs_time_rv",
            "radial_velocity",
            "radial_velocity_error",
            "outlier_status",
            "rad_vel_bary_corr",
            "vbroad",
            "vbroad_error",
            "vbroad_validity_flag",
            "rv_systematic_corr",
        ]
    ].to_numpy(float)
    w = 846 + np.arange(961) * 0.025
    ix = np.any(
        [
            abs((w / l - 1) * 299792.458 - 20.376) < 230
            for l in (850.036, 854.444, 866.452)
        ],
        axis=0,
    )
    arrays["wave"] = w[ix]
    for k in ("flux", "flux_error"):
        a = np.stack([vector(v)[ix] for v in z[k]])
        assert np.isfinite(a).all()
        arrays[k] = a.astype(np.float32)
    g = data([TARGET], "EPOCH_PHOTOMETRY").sort_values("g_obs_time")
    arrays["phot"] = g[
        [b + "_" + k for b in ["g", "bp", "rp"] for k in ["obs_time", "mag"]]
    ].to_numpy(float)
    arrays["phot_id"] = g.transit_id.to_numpy(str)
    for table, cols in [
        (
            "nss_two_body_orbit",
            "period period_error eccentricity arg_periastron t_periastron semi_amplitude_primary center_of_mass_velocity gof significance rv_n_obs_primary rv_n_good_obs_primary",
        ),
        ("nss_masses", "m1 m2_lower"),
        ("gaia_source", "parallax parallax_error pmra pmdec ruwe phot_g_mean_mag vbroad vbroad_error pseudocolour"),
    ]:
        t = tap(
            f"select * from gaiadr4.{table} where source_id={TARGET}",
            C.parent / ("follow79-" + table),
        )
        assert len(t) == 1 and t.source_id.iloc[0] == TARGET
        arrays[table] = t[cols.split()].to_numpy(float)[0]
    ast = data([TARGET])
    arrays["af"] = individual_af(ast)
    arrays["agis_noise"] = ast.agis_source_excess_noise.iloc[0]
    np.savez_compressed("checks.npz", **arrays, **tess())


if __name__ == "__main__":
    C.mkdir(parents=True, exist_ok=True)
    controls()
    geometry()
    release()
    release(False)
    supplemental()
