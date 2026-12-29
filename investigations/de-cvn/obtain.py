"""Fetch public comparison records. Data access adapted from the 51 Eri study."""

from pathlib import Path
import requests, gzip, io, time, zipfile
import numpy as np, pandas as pd
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
C = ROOT.parents[1] / "data/cache/de-cvn"
ESA = "https://gea.esac.esa.int/"
TARGET = "1550299304833675392"
BENCH = ["4373465352415301632", "1457486023639239296"]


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
    q = """SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, f.has_epoch_astrometry
 FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON f.source_id=g.source_id
 WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',201.72056,45.54545,3))
 AND g.phot_g_mean_mag BETWEEN 9.5 AND 14.0 AND g.bp_rp BETWEEN 0.3 AND 3.6"""
    full = tap(q, cache("field", q, ".csv"))
    (g,) = full[full.source_id == TARGET].itertuples()
    z = full.loc[
        (full.source_id != TARGET) & (full.has_epoch_astrometry == True)
    ].copy()
    z["d"] = np.hypot((z.ra - g.ra) * np.cos(np.deg2rad(g.dec)), z.dec - g.dec)
    z["rank"] = (
        ((z.phot_g_mean_mag - g.phot_g_mean_mag) / 0.45) ** 2
        + ((z.bp_rp - g.bp_rp) / 0.35) ** 2
        + (z.d / 2) ** 2
    )
    print(len(full), g, len(z))
    assert len(z) >= 48
    return z.sort_values(["rank", "source_id"]).iloc[:48]


def compress(d):
    # One independent along-scan measurement per FoV transit. Keep the
    # calibration and AGIS variants without using a five-parameter residual cut.
    rows = []
    for r in d.itertuples():

        def v(x):
            a = vector(x)
            return a if a.size == 10 else np.full(10, np.nan)

        a = v(r.obs_time_tcb) / 86400e9 + 5197.5
        ang = v(r.scan_pos_angle)
        y = v(r.centroid_pos_al)
        s = v(r.centroid_pos_error_al)
        p = r.parallax_factor_al
        c = v(r.colour_factor_al)
        ok = (
            np.isfinite(y + s + a + ang + p + r.obs_time_bary_corr)
            & (s > 0)
            & (abs(y) < 1e5)
        )
        ok[0] = False
        used = np.array(
            [x.strip() == "true" for x in str(r.used_by_agis_al).strip("()").split(",")]
        )
        if len(used) != 10:
            used = np.zeros(10, bool)
        j = ok & used
        row = dict(
            source_id=str(r.source_id),
            transit_id=str(r.transit_id),
            n=int(ok.sum()),
            agis=int(j.sum()),
        )
        if ok.sum() >= 3:

            def median(x):
                return float(np.median(x[ok]))

            t = median(a) + r.obs_time_bary_corr / 86400e9
            tdb = t - 1.550519768e-8 * (t + 2450000 - 2443144.5003725) - 6.55e-5 / 86400
            m = median(y)
            err = (
                1.253314
                * max(median(s), 1.4826 * median(abs(y - m)))
                / np.sqrt(ok.sum())
            )
            row.update(
                time=tdb,
                angle=median(ang),
                par=p,
                al=m,
                err=err,
                agis_al=np.median(y[j]) if j.sum() >= 3 else np.nan,
                gate=median(v(r.gates)),
                window=r.g_class,
                blend=int(bool(r.blended or r.multipeak)),
                color=median(c),
                mag=r.g_mag,
            )
        rows.append(row)
    a = pd.DataFrame(rows).sort_values(["time", "transit_id"], na_position="last")
    assert a.transit_id.is_unique
    return a


def comp(ids):
    with ThreadPoolExecutor(3) as ex:
        res = list(ex.map(data, ids))
    raw = pd.concat(res, ignore_index=True)
    sts = {}
    for sid in sum(ids, []):
        g = raw.loc[raw.source_id == sid]
        assert len(g) > 0
        sts[sid] = compress(g)
    return sts


def benchmarks():
    return comp([[j] for j in BENCH])


def field():
    s = pool()
    ids = s.source_id.tolist()
    return comp([ids[j : j + 4] for j in range(0, len(ids), 4)])


def render(d):
    # CSV in browseable form for target, packed arrays for comparison stars.
    return pd.concat(d.values(), ignore_index=True).to_csv(
        index=False, float_format="%.14g", lineterminator="\n"
    )


# Light curves from MAST. Single-sector public SPOC records only.
WD = [
    "tess2021175071901-s0040-0000000267574918-0211-" + v
    for v in ["s_lc.fits", "a_fast-lc.fits"]
] + [
    "tess2021204101404-s0041-0000000267574918-0212-" + v
    for v in ["s_lc.fits", "a_fast-lc.fits"]
]
DE = [
    "tess2019253231442-s0016-0000000446175401-0152-s_lc.fits",
    "tess2020049080258-s0022-0000000446175401-0174-s_lc.fits",
    "tess2020078014623-s0023-0000000446175401-0177-s_lc.fits",
    "tess2022057073128-s0049-0000000446175401-0221-s_lc.fits",
    "tess2022057073128-s0049-0000000446175401-0221-a_fast-lc.fits",
    "tess2024058030222-s0076-0000000446175401-0271-s_lc.fits",
]


def light(name):
    from astropy.io import fits

    p = download(
        C / name,
        "https://mast.stsci.edu/api/v0.1/Download/file",
        {"uri": "mast:TESS/product/" + name},
        b"SIMPLE",
    )
    info = {"name": name, "sha256": sha256(p.read_bytes()).hexdigest()}
    with fits.open(p) as h:
        q = h[0].header
        assert q["TICID"] == int(name.split("-")[2]) and q["SECTOR"] == int(
            name.split("-")[1][1:]
        )
        b = h[1].header
        assert b["TIMESYS"] == "TDB" and b["BJDREFI"] == 2457000 and b["BJDREFF"] == 0
        c = h[1].data
        v = np.stack(
            [
                np.array(c[k], dtype=float)
                for k in [
                    "TIME",
                    "SAP_FLUX",
                    "SAP_FLUX_ERR",
                    "PDCSAP_FLUX",
                    "PDCSAP_FLUX_ERR",
                    "QUALITY",
                    "SAP_BKG",
                ]
            ]
        )
        info.update(
            sector=q["SECTOR"],
            tic=q["TICID"],
            rows=len(c),
            cadence=b["TIMEDEL"] * 86400,
            crowd=b.get("CROWDSAP"),
            start=b["TSTART"],
            stop=b["TSTOP"],
        )
        assert np.isclose(info["cadence"], 20 if "fast" in name else 120, atol=0.01)
    return info, v


def tess():
    import json
    from eclipses import windows

    metadata = []
    files = {}
    with ThreadPoolExecutor(3) as ex:
        for h, v in ex.map(light, WD + DE):
            fast = int(round(h["cadence"]))
            wd = h["tic"] == 267574918
            label = ("wd" if wd else "de") + str(h["sector"]) + "_" + str(fast)
            h["label"] = label
            a = windows(v, fast, wd)
            files[label] = a
            if not wd:
                b = windows(v, fast, pdc=True)
                files[label + "_pdc"] = b
                if fast == 120:
                    files[label + "_null"] = windows(v, fast, off=0.25)
            metadata.append(h)
    files["manifest"] = np.array(json.dumps(metadata, sort_keys=True))
    return files


def photometry():
    a = data([TARGET], "EPOCH_PHOTOMETRY_CCD")
    rows = []
    for r in a.itertuples():
        b = vector(r.af_obs_time) + 5197.5
        t = b - 1.550519768e-8 * (b + 2450000 - 2443144.5003725) - 6.55e-5 / 86400
        flags = vector(r.phot_ccd_proc_flags)[1:10]
        assert len(t) == len(flags) == 9
        rows.extend(
            zip(
                [str(r.transit_id)] * 9,
                t,
                vector(r.af_flux),
                vector(r.af_flux_error),
                flags,
                strict=True,
            )
        )
    return pd.DataFrame(rows, columns=["transit", "time", "flux", "error", "flag"])


def catalog():
    q = f"SELECT source_id,parallax,parallax_error,pmra,pmdec,ruwe,radial_velocity,rv_nb_transits,phot_g_mean_mag,bp_rp FROM gaiadr4.gaia_source WHERE source_id={TARGET}"
    return tap(q, cache("dr4", q, ".csv"))


def audit():
    """Regenerate the offline inputs from public archives without replacing them."""

    def same(name, rebuilt):
        stored = pd.read_csv(
            ROOT / name, dtype={"transit": str, "source_id": str, "transit_id": str}
        )
        for col in ["transit", "transit_id", "source_id"]:
            if col in stored:
                assert stored[col].tolist() == rebuilt[col].tolist()
        pd.testing.assert_frame_equal(
            stored,
            rebuilt.reset_index(drop=True),
            check_dtype=False,
            rtol=1e-12,
            atol=1e-10,
        )

    all_sky = {**benchmarks(), **field()}
    same("comparison.csv.gz", pd.concat(all_sky.values(), ignore_index=True))
    same("transits.csv", comp([[TARGET]])[TARGET])
    same("contacts.csv.gz", photometry())
    z = tess()
    with np.load(ROOT / "windows.npz") as q:
        assert set(z) == set(q.files)
        for k, v in z.items():
            np.testing.assert_array_equal(v, q[k])
    print(
        "Matched target transits, 50 comparisons, Gaia photometry, TESS windows and FITS hashes."
    )
    print(catalog().to_string(index=False))


if __name__ == "__main__":
    audit()
