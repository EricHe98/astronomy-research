"""Public metadata and scans. Download to the ignored cache only."""

import gzip
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

C = Path("../../data/cache/cepheids")
ESA = "https://gea.esac.esa.int/"
IDS = {
    "V1334": "1964855904803120640",
    "SU": "2031776202613700480",
    "V350": "4080122796947250176",
    "FN": "5307761545524640256",
}


USED = set()


def download(p, url, params, token, timeout=230):
    C.mkdir(parents=True, exist_ok=True)
    USED.add(p)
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


def tap(name, sql):
    path = C / (name + ".csv")
    query = path.with_suffix(".adql")
    if query.exists() and query.read_text(encoding="utf8") != sql:
        raise ValueError(f"Stale SQL cache for {name}. Use a fresh cache.")
    p = download(
        path,
        ESA + "tap-server/tap/sync",
        dict(REQUEST="doQuery", LANG="ADQL", QUERY=sql, FORMAT="csv"),
        b"source_id",
    )
    query.write_text(sql, encoding="utf8")
    return pd.read_csv(p, dtype={"source_id": str})


def meta(name):
    ra, de, R, g1, g2 = (147.17282, -55.51953, 3.0, 9.1, 10.55)
    sql = f"""SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_astrometry,f.has_epoch_photometry
 FROM gaiadr4.gaia_source g JOIN gaiadr4.all_source_flags f ON g.source_id=f.source_id
 WHERE g.phot_g_mean_mag BETWEEN {g1} AND {g2} AND
 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',{ra},{de},{R}))"""
    d = tap(name + "pool", sql)
    t = d[d.source_id == IDS[name]].iloc[0]
    a = d[(d.source_id != IDS[name]) & d.has_epoch_astrometry].dropna().copy()
    a["metric"] = ((a.phot_g_mean_mag - t.phot_g_mean_mag) / 0.35) ** 2 + (
        (a.bp_rp - t.bp_rp) / 0.5
    ) ** 2
    a = a.sort_values(["metric", "source_id"]).head(24)
    assert len(a) >= 16
    return a


def data(ids, kind="EPOCH_ASTROMETRY"):
    from hashlib import sha256

    code = kind + "_" + sha256(",".join(ids).encode()).hexdigest()[:20]
    p = download(
        C / (code + ".bin"),
        ESA + "data-server/data",
        dict(
            RETRIEVAL_TYPE=kind,
            ID=",".join(ids),
            RELEASE="Gaia DR4",
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            VALID_DATA="false",
        ),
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


def reduce_scan(g, photo=None):
    assert g.transit_id.is_unique and g.source_id.nunique() == 1
    if photo is not None:
        photo = photo[photo.source_id == g.source_id.iloc[0]].set_index("transit_id")
        assert photo.index.is_unique
    a = []
    for r in g.itertuples():
        accepted = np.array([i.strip() == "true" for i in r.used_by_agis_al.strip("()").split(",")])
        t = (vector(r.obs_time_tcb) + r.obs_time_bary_corr) / 86400.0e9 + 55197.5
        pa = vector(r.scan_pos_angle)
        w = vector(r.centroid_pos_al)
        e = vector(r.centroid_pos_error_al)
        ok = np.isfinite(w + e + pa + t + r.parallax_factor_al) & (e > 0)
        ok[0] = False
        if sum(ok) < 3:
            continue
        good = ok & accepted
        keep = good if sum(good) >= 3 else ok

        def stats(m):
            y = np.median(w[m])
            err = max(np.median(e[m]), 1.4826 * np.median(abs(w[m] - y)))
            return [y, 1.2533 * err / np.sqrt(sum(m))]

        flux = col = rp = 0.0
        if photo is not None and r.transit_id in photo.index:
            f = photo.loc[r.transit_id]
            if np.isfinite(f.g_flux) and f.g_flux > 0:
                flux = f.g_flux
            if np.isfinite(f.rp_flux):
                rp = f.rp_flux
            if np.isfinite(f.bp_mag + f.rp_mag):
                col = f.bp_mag - f.rp_mag
        gate = np.median(vector(r.gates)[keep])
        a.append(
            [
                np.median(t[keep]),
                np.median(pa[keep]),
                r.parallax_factor_al,
                *stats(keep),
                sum(good),
                *stats(ok),
                sum(ok),
                int(r.blended or r.multipeak),
                flux,
                col,
                gate,
                ((int(r.transit_id) >> 15) & 3),
                np.median(vector(r.colour_factor_al)[keep]),
                rp,
            ]
        )
    return np.round(sorted(a), 8)


def packets(ids, photo=None):
    d = data(ids)
    return {sid: reduce_scan(b, photo) for sid, b in d.groupby("source_id")}


def ultraviolet():
    """Compact, continuum-normalized stellar models and the observed G140L flux scale."""
    from astropy.io import fits

    name = "oe2e03010_x1d.fits"
    p = download(C / name, "https://mast.stsci.edu/api/v0.1/Download/file",
                 {"uri": "mast:HST/product/" + name}, b"SIMPLE")
    with fits.open(p) as h:
        header, row = h[0].header, h[1].data[0]
        assert header["TARGNAME"] == "V-FN-VEL" and header["OPT_ELEM"] == "G140L"
        assert header["ROOTNAME"] == "oe2e03010" and len(h[1].data) == 1
        use = (row["DQ"] == 0) & np.isfinite(row["FLUX"]) & (row["ERROR"] > 0)
        w = row["WAVELENGTH"][use]
        f = row["FLUX"][use].astype(float)
        bins = np.arange(1250, 1651, 25)
        flux = np.array([np.median(f[abs(w - x) < 12.5]) for x in bins])
        assert flux.min() > 0

    url = "https://archive.stsci.edu/hlsps/bosz/bosz2024/"
    wave = "bosz2024_wave_r50000.txt"
    w = np.loadtxt(download(C / wave, url + "wavelength_grids/" + wave, {}, b"5.000"))
    ix = (w > 1230) & (w < 1670)
    dw = np.log(w[ix][-1]/w[ix][0]) / (ix.sum()-1)
    assert np.max(abs(np.log(w[ix]/w[ix][0]) / dw - np.arange(ix.sum()))) < 0.02
    models = []
    for t in (14500, 15000, 15500):
        name = f"bosz2024_ap_t{t}_g+4.0_m+0.00_a+0.00_c+0.00_v2_r50000_resam.txt.gz"
        p = download(C / name, url + "r50000/m+0.00/" + name, {}, b"\x1f\x8b")
        intensity, continuum = np.loadtxt(p)[ix].T
        r = intensity / continuum
        assert 0 < r.min() < r.max() < 2.
        models.append(np.rint(r*10000).astype("<u2"))
    return dict(uv_flux=flux, uv_grid=np.array([w[ix][0], dw]), uv_lines=np.array(models))


def archive():
    import json
    from hashlib import sha256

    USED.clear()


    ids = list(IDS.values())
    group = ",".join(ids)
    fn = IDS["FN"]
    rv = data([fn], "EPOCH_PARAMETERS_RVS_SINGLE")
    assert len(rv) == 32 and rv.rv_validity_flag.all()
    out = {
        "rv": rv[["obs_time_rv", "radial_velocity", "radial_velocity_error"]].to_numpy()
        + [55197.5, 0, 0]
    }
    counts = {}
    for subset in [ids[:3], [fn]]:
        ph = data(subset, "EPOCH_PHOTOMETRY")
        raw = data(subset)
        for k, i in IDS.items():
            if i not in subset:
                continue
            g = raw[raw.source_id == i]
            counts[k] = [len(g), len(ph[ph.source_id == i])]
            out[k] = reduce_scan(g, ph)
    src = tap("src", f"SELECT * FROM gaiadr4.gaia_source WHERE source_id IN ({group})")
    orb = tap("nss", f"SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({group})")
    cols = [
        "source_id",
        "solution_type", "flags",
        "period",
        "period_error",
        "eccentricity",
        "inclination",
        "inclination_error",
        "pos_ascending_node",
        "arg_periastron",
        "semi_major_axis",
        "semi_major_axis_error",
        "parallax",
        "parallax_error",
    ]
    var = tap("vari_cepheid", f"SELECT * FROM gaiadr4.vari_cepheid WHERE source_id = {fn}")
    field = tap(
        "field",
        "select source_id,ra,dec,phot_g_mean_mag,bp_rp from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',147.17282,-55.51953,0.00556))",
    )
    assert set(src.source_id) == set(orb.source_id) == set(ids)
    assert var.source_id.tolist() == [fn]

    def rows(d):
        return json.loads(d.to_json(orient="records", double_precision=15))

    info = src[
        [
            "source_id",
            "ra",
            "dec",
            "phot_g_mean_mag",
            "bp_rp",
            "ipd_frac_multi_peak",
            "tentative_parallax_bias",
            "blended",
        ]
    ]
    target = info[info.source_id == fn].iloc[0]
    assert abs(target.ra - 147.17288) < 0.0002 and abs(target.dec + 55.51956) < 0.0002
    control = meta("FN")
    fs = list(control.source_id)
    md_controls = {}
    for name, tbl in [
        ("c_nss", "nss_two_body_orbit"),
        ("c_src", "gaia_source"),
        ("c_acc", "nss_acceleration_astro"),
    ]:
        raw = tap(name, f"select * from gaiadr4.{tbl} where source_id in ({','.join(fs)})")
        use = [
            "source_id",
            "solution_type",
            "period",
            "period_error",
            "ipd_frac_multi_peak",
            "ruwe",
            "semi_minor_axis",
            "semi_major_axis",
            "gof",
        ]
        md_controls[name] = rows(raw[raw.columns.intersection(use)])
    assert all(set(r["source_id"] for r in v) <= set(fs) for v in md_controls.values())
    assert len(md_controls["c_src"]) == len(fs)
    samples = {}
    for i in range(0, len(fs), 6):
        samples.update(packets(fs[i : i + 6]))
    for i, s in enumerate(fs):
        out[f"field{i}"] = samples[s][:, :9]
    assert np.isfinite(out["rv"]).all()
    md = dict(
        field_check=md_controls,
        ids=IDS,
        counts=counts,
        orbits=rows(orb[cols]),
        sources=rows(info),
        nearby=rows(field),
        photometry=rows(
            var[
                [
                    "source_id",
                    "type_best_classification",
                    "mode_best_classification",
                    "fund_freq1",
                    "peak_to_peak_g",
                ]
            ]
        ),
        controls=rows(control[["source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "metric"]]),
    )
    mass = tap("masses", f"select * from gaiadr4.nss_masses where source_id = {fn}")
    md["prior"] = rows(
        mass[["source_id", "m1", "m1_lower", "m1_upper", "m2", "m2_lower", "m2_upper", "m1_ref",
              "flag", "fluxratio_lower", "fluxratio_upper", "combination_method"]]
    )
    md["extra"] = {}
    for name in ["rvs_two_body_orbit","nss_multiple_orbits","nss_two_body_orbit_supp",
                 "nss_acceleration_astro_supp","nss_masses_supp"]:
        res = tap("audit_"+name, f"SELECT * FROM gaiadr4.{name} WHERE source_id={fn}")
        md["extra"][name] = rows(res)
    assert var[["source_orbital_period","orbit_k","orbit_tp","orbit_eccentricity","orbit_omega"]].isna().all().all()
    md["vari_orbit_null"] = True
    out.update(ultraviolet())
    md["download_sha256"] = {p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(USED)}
    out["meta"] = json.dumps(md, allow_nan=False)
    return out


if __name__ == "__main__":
    import argparse

    arg = argparse.ArgumentParser()
    arg.add_argument("destination", type=Path)
    path = arg.parse_args().destination
    if path.exists():
        raise FileExistsError(path)
    np.savez_compressed(path, **archive())
