"""Public metadata and scans. Download to the ignored cache only."""

import gzip
import io
import itertools
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/aye")

ESA = "https://gea.esac.esa.int/"
TARGET = "2032454944878107008"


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


def catalog():
    """Nearest 48 DR4 controls in magnitude and colour, with no fit-quality filter."""
    f = Path("../../data/cache/field78.csv")
    if not f.exists():
        query = "SELECT TOP 3000 g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_astrometry,f.has_epoch_photometry\nFROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id\nWHERE g.phot_g_mean_mag BETWEEN 14.4 AND 16.4 AND\n1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',295.00475,30.131489,0.18)) ORDER BY g.source_id"
        f.parent.mkdir(parents=True, exist_ok=True)
        r = requests.post(
            ESA + "tap-server/tap/async",
            data={
                "REQUEST": "doQuery",
                "QUERY": query,
                "LANG": "ADQL",
                "FORMAT": "csv",
                "PHASE": "RUN",
            },
            allow_redirects=False,
            timeout=60,
        )
        r.raise_for_status()
        url = r.headers["Location"]
        for _ in range(120):
            phase = requests.get(url + "/phase", timeout=40)
            phase.raise_for_status()
            if phase.text.strip() == "COMPLETED":
                break
            assert phase.text.strip() not in ("ERROR", "ABORTED")
            time.sleep(2)
        else:
            raise TimeoutError(url)
        result = requests.get(url + "/results/result", timeout=80)
        result.raise_for_status()
        assert result.content.startswith(b"source_id,")
        f.write_bytes(result.content)
    d = pd.read_csv(f, dtype={"source_id": str})
    assert len(d) < 3000
    t = d[d.source_id == TARGET].iloc[0]
    sel = d[d.has_epoch_astrometry & d.bp_rp.notna() & d.source_id.ne(TARGET)].copy()
    sel["metric"] = ((sel.phot_g_mean_mag - t.phot_g_mean_mag) / 0.35) ** 2 + (
        (sel.bp_rp - t.bp_rp) / 0.25
    ) ** 2
    return sel.sort_values(["metric", "source_id"]).head(48)


BENCH = "292069737612587648"  # HD 9939


def comparison():
    from concurrent.futures import ThreadPoolExecutor

    ids = catalog().source_id.to_list()
    batches = [ids[k : k + 4] for k in range(0, len(ids), 4)]
    with ThreadPoolExecutor(3) as pool:
        rows = list(pool.map(data, batches))
    return pd.concat([data([BENCH]), *rows], ignore_index=True)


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


def photo(ids):
    g = data([TARGET], "EPOCH_PHOTOMETRY").set_index("transit_id")
    return g.reindex(ids)[
        ["g_flux", "g_flux_error", "bp_mag", "rp_mag", "g_obs_time"]
    ].to_numpy()


def catalog_check():
    f = download(
        C.parent / "vari_ml78.csv",
        ESA + "tap-server/tap/sync",
        {
            "REQUEST": "doQuery",
            "QUERY": "select * from gaiadr4.vari_microlensing where source_id="
            + TARGET,
            "LANG": "ADQL",
            "FORMAT": "csv",
        },
        b"paczynski3",
    )
    row = pd.read_csv(f, dtype={"source_id": str})
    assert row.source_id.tolist() == [TARGET]
    return (
        row[
            [
                "paczynski3_einstein_radius",
                "paczynski3_einstein_radius_error",
                "paczynski2_chi2_dof",
                "paczynski3_chi2_dof",
            ]
        ]
        .iloc[0]
        .to_numpy()
    )


def field():
    from calibration import table

    download(
        C.parent / "cds78",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        {"-source": "J/A+A/633/A98", "-out.max": 30000},
        b"#Table",
    )
    d = comparison()
    meta = catalog()
    s, k, drop = compact(data([TARGET]), blind=True)
    ground = table()
    vals = {
        "catalogue": catalog_check(),
        "forecast": s,
        "predicted_ids": np.array(k),
        "missing": np.array(sorted(drop)),
        "g": photo(k),
        "ground": ground[(ground[:, 3] > 1) & (ground[:, 3] < 8)],
        "roster": meta.source_id.to_numpy(dtype="U20"),
        "colours": meta[["phot_g_mean_mag", "bp_rp"]].to_numpy(),
    }
    for i, name in enumerate([BENCH] + list(meta.source_id)):
        a, _, lost = compact(d[d.source_id.eq(name)])
        key = "benchmark" if i == 0 else f"field{i - 1}"
        vals[key] = a[:, :9]
        vals[key + "_loss"] = len(lost)
    np.savez_compressed("field.npz", **vals)


def target():
    ref = np.load("field.npz", allow_pickle=False)
    raw = data([TARGET])
    a, k, lost = compact(raw)
    # Rebuild the frozen medians, then verify the separate AGIS-only
    # column is exactly a one-CCD deletion, not a broad quality cut.
    extreme = []
    for row in raw.itertuples():
        if row.transit_id not in k:
            continue
        y = vector(row.centroid_pos_al)[1:]
        for j in np.flatnonzero(abs(y - np.nanmedian(y)) > 100):
            extreme.append((row.transit_id, j + 1, y[j]))
    assert len(extreme) == 1 and extreme[0][:2] == ("100475055698753033", 1)
    assert abs(extreme[0][2] - 1202.464) < 0.001
    assert a[:, 9].sum() - a[:, 10].sum() == 1 and a[k.index(extreme[0][0]), 10] == 8
    assert raw.loc[raw.transit_id == extreme[0][0], "used_by_agis_al"].iloc[0].split(",")[1].strip() == "false"
    np.testing.assert_array_equal(ref["predicted_ids"], k)
    np.testing.assert_array_equal(ref["missing"], sorted(lost))
    np.testing.assert_allclose(ref["forecast"], a[:, :7], rtol=0, atol=1e-9)
    # Store complete visit-level measurements, including diagnostics.
    columns = [
        "bjd",
        "tc",
        "obs_n",
        "obs_e",
        "scan_n",
        "scan_e",
        "par_al",
        "al",
        "error",
        "n",
        "n_agis",
        "al_agis",
        "error_agis",
        "flagged",
        "gate",
        "colour",
        "g_class",
    ]
    v = pd.DataFrame(a, columns=columns)
    v.insert(0, "transit_id", k)
    v.to_csv("visits.csv", index=False, lineterminator="\n", float_format="%.15g")


def light_check():
    """Retrospective detector-state cut and line information, never used for the lock."""
    wanted = np.load("field.npz", allow_pickle=False)["predicted_ids"]

    def one(kind):
        d = data([TARGET], kind).set_index("transit_id", verify_integrity=True)
        assert d.index.is_unique
        return d

    xp = one("EPOCH_SPECTRUM_XP").loc[wanted]
    crowd = one("EPOCH_SPECTRUM_XP_CROWDING")
    rv = one("EPOCH_SPECTRUM_RVS")
    er = one("EPOCH_PARAMETERS_RVS_SINGLE").loc[rv.index]
    assert not er.rv_validity_flag.any() and er.radial_velocity.isna().all()
    assert rv.is_contaminated.dtype.kind == "b" and len(rv) == 42
    ok = rv.loc[~rv.is_contaminated]
    errors = np.stack(ok.flux_error.map(vector))
    assert errors.shape == (40, 961)
    # Total inverse variance per channel suffices for a fixed hypothetical shift.
    inv = np.zeros_like(errors)
    np.divide(1, errors**2, out=inv, where=np.isfinite(errors) & (errors > 0))

    # Flux-calibrated integrated BP/RP is already in field.npz. Compress the raw
    # prism data to broad, internal shape indices, never an absolute flux scale.
    def shape(b, edges):
        y = []
        for row in xp.itertuples():
            pw, fl = (
                vector(getattr(row, b + "_" + s)) for s in ("pseudo_wavelength", "flux")
            )
            assert np.all(np.diff(pw) > 0)
            grid = np.arange(edges[0], edges[-1], 0.5)
            f = np.interp(grid, pw, fl, left=np.nan, right=np.nan)
            y.append(
                [
                    f[(grid >= lo) & (grid < hi)].mean()
                    for lo, hi in itertools.pairwise(edges)
                ]
            )
        return np.array(y)

    np.savez_compressed(
        "light.npz",
        ids=wanted,
        state=xp[["bp_gate", "rp_gate", "window_class"]].to_numpy(int),
        crowd=xp.index.isin(crowd.index),
        bp=shape("bp", [16, 22, 28]),
        rp=shape("rp", [16, 28, 40]),
        rv_ids=rv.index.to_numpy(str),
        rv_mask=rv.is_contaminated.to_numpy(),
        rv_ivar=inv.sum(0),
    )


if __name__ == "__main__":
    field()
    target()
    light_check()
