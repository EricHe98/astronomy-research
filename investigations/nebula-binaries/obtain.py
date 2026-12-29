"""Download everything and write the committed data files verbatim.

Network stage only. The committed tables carry the sufficient rows the
offline analysis needs, with identifiers as text and deterministic sorts
ending in source_id. Re-running this from a warm cache rewrites the same
bytes; re-running it cold takes a while, mostly in DataLink.

Usage: python obtain.py [census|screen|followup|ps1|all]
"""

import gzip
import io
import hashlib
import json
import sys
import zipfile

import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import Pool

import numpy as np
import pandas as pd

from archives import (C, HERE, along_scan, build, catalogue, dr3, epoch_batches,
                      epochs, gaia_sources, match, photometry, query,
                      radial_velocities, tap)
from models import prepare, search, template_test

WD_3132 = "5420219732237743104"  # ionizing star; EDR3 5420219732233481472

COLS = {
    "nss_two_body_orbit": "source_id solution_type subtype period period_error "
        "eccentricity eccentricity_error inclination inclination_error "
        "arg_periastron pos_ascending_node pos_ascending_node_error "
        "semi_major_axis semi_major_axis_error parallax parallax_error "
        "significance gof efficiency flags semi_amplitude_primary "
        "semi_amplitude_primary_error center_of_mass_velocity mass_function "
        "astrometric_jitter t_periastron g_luminosity_ratio mass_ratio".split(),
    "nss_acceleration_astro": "source_id solution_type parallax parallax_error "
        "acceleration_ra acceleration_ra_error acceleration_dec "
        "acceleration_dec_error derivative_acceleration_ra "
        "derivative_acceleration_dec significance gof efficiency flags".split(),
    "nss_non_linear_spectro": ["source_id", "solution_type"],
    "nss_multiple_orbits": ["source_id", "solution_type", "period", "period2"],
    "vari_eclipsing_binary": "source_id frequency frequency_error reference_time "
        "global_ranking reduced_chi2 derived_primary_ecl_depth "
        "derived_secondary_ecl_depth derived_primary_ecl_duration "
        "g_signal_to_noise g_num_obs classification_score sample_classification".split(),
    "vari_compact_companion": ["source_id", "period", "period_error"],
    "vari_classifier_feature": "source_id ls_frequency ls_frequency_ls_power_g_fov "
        "ls_frequency_fap_log10_g_fov hybrid_frequency model_frequency "
        "model_half_frequency source_density_r100_arcsec".split(),
    "vari_classifier_result": "source_id classifier_name classifier_best_class_name "
        "classifier_best_class_prob prob_ecl prob_ea_eb prob_ew prob_ell prob_cv".split(),
    "nss_masses": "source_id m1 m1_lower m1_upper m2 m2_lower m2_upper fluxratio "
        "fluxratio_lower fluxratio_upper combination_method m1_ref flag".split(),
    "nss_resolved_pair": "source_id source_id_secondary solution_type separation "
        "separation_au parallax parallax_error "
        "curvature_relative_motion_significance gof_with_astrometric_jitter".split(),
    "nss_vim_fl": "source_id solution_type significance gof efficiency flags".split(),
    "rvs_two_body_orbit": "source_id rv_nb_combined_transits rv_nb_deblended_transits "
        "center_of_mass_velocity center_of_mass_velocity_error semi_amplitude_primary "
        "semi_amplitude_primary_error period period_error t_periastron eccentricity "
        "arg_periastron arg_periastron_error inclination".split(),
    "nss_multiplicity": ["source_id", "number_of_pairs", "related_sources"],
}
DR3_COLS = {
    "nss_two_body_orbit": "source_id nss_solution_type period eccentricity "
        "inclination significance".split(),
    "vari_eclipsing_binary": ["source_id", "frequency", "frequency_error"],
    "nss_acceleration_astro": ["source_id", "nss_solution_type", "significance"],
    "nss_non_linear_spectro": ["source_id", "nss_solution_type"],
}


def write_csv(d, name, sort):
    d = d.sort_values(sort).reset_index(drop=True)
    path = HERE / name
    if name.endswith(".gz"):
        d.to_csv(path, index=False, lineterminator="\n", float_format="%.12g",
                 compression={"method": "gzip", "mtime": 0})
    else:
        d.to_csv(path, index=False, lineterminator="\n", float_format="%.12g")
    print(name, len(d), path.stat().st_size, flush=True)
    return d


def records(d, cols):
    if not len(d):
        return []
    cols = [c for c in cols if c in d.columns]
    d = d[cols].sort_values(["source_id"] + [c for c in cols[1:3]]).reset_index(drop=True)
    # pandas JSON keeps Int64 and turns NaN into null, which json can't do alone
    return json.loads(d.to_json(orient="records", double_precision=15))


def census_stage():
    d, counts = build()
    ids = d.source_id.dropna().tolist()
    src = gaia_sources(ids)
    f = query(ids)
    g = dr3(d.edr3.tolist())
    jones, jmeta = catalogue()
    jm = match(d, jones)

    # The 39 same-identifier sensitivity sources from Amendment 1.
    ng = tap("SELECT dr3_source_id, source_id, angular_distance, probable_match "
             f"FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({','.join(sorted(d.edr3))})",
             "dr3neighbourhood")
    un = set(d[d.source_id.isna()].edr3)
    same = sorted(un & set(ng[ng.dr3_source_id == ng.source_id].dr3_source_id))
    sens = query(same, tables=["nss_two_body_orbit", "nss_acceleration_astro",
                               "vari_eclipsing_binary", "nss_resolved_pair"], tag="sens")
    wd = query([WD_3132], tag="ngc3132wd")

    sample = d.merge(src, on="source_id", how="left", validate="m:1")
    sample["in_jones"] = sample.edr3.isin(jm)
    sample["jones_tables"] = sample.edr3.map(
        lambda k: ";".join(sorted({x["table"] for x in jm.get(k, [])})) or None)
    sample["jones_period"] = sample.edr3.map(
        lambda k: next((float(x["period"]) for x in jm.get(k, [])
                        if np.isfinite(x["period"])), np.nan))
    sample["sensitivity"] = sample.edr3.isin(same)
    write_csv(sample, "sample.csv.gz", ["png", "edr3"])

    hits = sorted(set(f["nss_two_body_orbit"].source_id)
                  | set(f["nss_acceleration_astro"].source_id)
                  | set(f["vari_eclipsing_binary"].source_id))
    neighbours = {}
    for r in src[src.source_id.isin(hits)].itertuples():
        q = ("SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,"
             "pmra,pmdec,ruwe FROM gaiadr4.gaia_source "
             f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},"
             f"{10/3600})) AND phot_g_mean_mag<20")
        v = tap(q, "neigh")
        v["sep_arcsec"] = np.hypot((v.ra - r.ra) * np.cos(np.radians(r.dec)),
                                   v.dec - r.dec) * 3600
        neighbours[r.source_id] = records(
            v.rename(columns=dict(source_id="source_id")),
            "source_id sep_arcsec phot_g_mean_mag bp_rp parallax pmra pmdec ruwe".split())

    cat = dict(
        counts=counts, jones=jmeta, sensitivity_ids=same,
        dr4={k: records(v, COLS.get(k, ["source_id"])) for k, v in f.items()},
        dr3={k: records(v, DR3_COLS.get(k, ["source_id"])) for k, v in g.items()},
        sensitivity={k: records(v, COLS.get(k, ["source_id"])) for k, v in sens.items()},
        ngc3132_wd={k: records(v, COLS.get(k, ["source_id"])) for k, v in wd.items()},
        neighbours=neighbours,
        ngc3132_wd_source=records(gaia_sources([WD_3132], tag="ngc3132wd-src"),
                                  list(src.columns)),
    )
    blob = gzip.compress(json.dumps(cat, allow_nan=False, sort_keys=True).encode(),
                         mtime=0)
    (HERE / "catalogue.json.gz").write_bytes(blob)
    print("catalogue.json.gz", len(blob), flush=True)

    # Raw epochs for every orbit, acceleration and eclipsing hit, plus the
    # NGC 3132 ionizing star, whose catalogue entry is its bright neighbour.
    epoch_ids = sorted(set(hits) | set(f["vari_eclipsing_binary"].source_id) | {WD_3132})
    flags = epoch_batches("EPOCH_FLAGS_NSS", epoch_ids, size=8, workers=6)
    al = along_scan(epoch_batches("EPOCH_ASTROMETRY", epoch_ids, size=8, workers=6), flags)
    rvs = radial_velocities(epoch_batches("EPOCH_PARAMETERS_RVS_SINGLE", epoch_ids,
                                          size=8, workers=6))
    rows = [dict(source_id=sid, t=r[0], scan_deg=r[1], parallax_factor=r[2],
                 along_mas=r[3], sigma_mas=r[4], n_ccd=int(r[5]), nss=int(r[6]))
            for sid, a in al.items() for r in a]
    write_csv(pd.DataFrame(rows), "transits.csv.gz", ["source_id", "t"])
    rows = [dict(source_id=sid, t=r[0], rv=r[1], rv_error=r[2])
            for sid, a in rvs.items() for r in a]
    write_csv(pd.DataFrame(rows), "velocities.csv.gz", ["source_id", "t"])
    return d, f


def photometry_stage():
    sample = pd.read_csv(HERE / "sample.csv.gz", dtype={"source_id": str, "edr3": str})
    ids = sorted(sample.source_id.dropna())

    def one(sid):
        return epochs("EPOCH_PHOTOMETRY", [sid])

    with ThreadPoolExecutor(32) as pool:
        parts = list(pool.map(one, ids))
    table = pd.concat([p for p in parts if len(p)], ignore_index=True)
    g = photometry(table)
    rows = [dict(source_id=sid, t=r[0], flux=r[1], flux_error=r[2], mag=r[3])
            for sid, a in g.items() for r in a]
    write_csv(pd.DataFrame(rows), "visits.csv.gz", ["source_id", "t"])


_VISITS = {}


def _screen_one(sid):
    C.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha256(sid.encode()).hexdigest()[:16]
    path = C / f"screen-{key}.json"
    if path.exists():
        return json.loads(path.read_text())
    t, y, e = prepare(_VISITS[sid])
    r = search(t, y, e, flips=32, seed=int(sid[-6:]))
    r = dict(source_id=sid, **{k: v for k, v in r.items() if k != "beta"},
             **{f"beta{i}": v for i, v in enumerate(r["beta"])})
    # Atomic per-source checkpoint: an interrupted run can leave a temporary
    # file behind, but it can't leave a half-written result we'll later trust.
    import os
    tmp = path.with_suffix(f".json.tmp{os.getpid()}")
    tmp.write_text(json.dumps(r, allow_nan=False))
    tmp.replace(path)
    return r


def screen_stage():
    global _VISITS
    visits = pd.read_csv(HERE / "visits.csv.gz", dtype={"source_id": str})
    _VISITS = {sid: g[["t", "flux", "flux_error", "mag"]].to_numpy(float)
               for sid, g in visits.groupby("source_id")}
    ids = sorted(sid for sid, a in _VISITS.items() if len(a) >= 40)
    print("screening", len(ids), flush=True)
    import multiprocessing as mp
    with mp.get_context("fork").Pool(14) as pool:
        out = []
        for i, r in enumerate(pool.imap_unordered(_screen_one, ids, chunksize=4), 1):
            out.append(r)
            if i % 250 == 0:
                print(i, flush=True)
    write_csv(pd.DataFrame(out), "screen.csv.gz", ["source_id"])



# --- independent follow-up ---
def to_tcb(bjd):
    return Time(np.asarray(bjd, float), format="jd", scale="tdb").tcb.jd - 2455197.5


def asassn(client, sid, ra, dec):
    """Target plus up to three neighbours within an arcminute, cached per star."""
    cone = client.cone_search(float(ra), float(dec), 60, units="arcsec")
    if not cone:
        return [], dict(status="no ASAS-SN source within 60 arcsec")
    cone = sorted(cone, key=lambda r: r["sep_arcsec"])
    target = cone[0] if cone[0]["sep_arcsec"] <= 2 else None
    rows, used = [], []
    chosen = ([target] if target else []) + [r for r in cone if r is not target][:3]
    for star in chosen:
        path = C / f"asassn-{star['star_id']}.csv.gz"
        if not path.exists():
            lc = client.star_lc(star["star_id"], product="subtracted_ref", cols="full")
            d = lc.to_pandas()
            tmp = path.with_suffix(".tmp.gz")
            d.to_csv(tmp, index=False)
            tmp.replace(path)
        d = pd.read_csv(path)
        d = d[(d.quality == 0) & np.isfinite(d.flux) & (d.flux_err > 0)]
        used.append(dict(star_id=int(star["star_id"]), sep=float(star["sep_arcsec"]),
                         target=bool(target and star is target), n=len(d)))
        times = to_tcb(d.bjd.to_numpy(float))
        for r, tt in zip(d.itertuples(), times):
            rows.append(dict(source_id=sid, archive="ASAS-SN", object=str(star["star_id"]),
                             band=r.band, sep_arcsec=float(star["sep_arcsec"]),
                             target=bool(target and star is target),
                             t_tcb=float(tt), flux=float(r.flux),
                             flux_error=float(r.flux_err)))
    return rows, dict(cone=len(cone), used=used,
                      target_sep=float(target["sep_arcsec"]) if target else None)


def ztf(sid, ra, dec):
    """Two honest attempts. IRSA has been returning proxy errors all week."""
    path = C / f"ztf-{sid}.csv"
    failed = C / f"ztf-{sid}.failed"
    if failed.exists():
        return [], dict(status=f"unavailable: {failed.read_text()}")
    if not path.exists():
        last = None
        for _ in range(2):
            try:
                r = requests.get(
                    "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
                    params=dict(POS=f"CIRCLE {ra} {dec} {60/3600}", FORMAT="csv",
                                COLLECTION="ztf_dr24"), timeout=90)
                if r.ok and b"oid" in r.content[:500]:
                    tmp = path.with_suffix(".tmp")
                    tmp.write_bytes(r.content)
                    tmp.replace(path)
                    break
                last = f"HTTP {r.status_code}, {len(r.content)} bytes"
            except Exception as e:  # noqa: BLE001
                last = str(e)[:200]
        if not path.exists():
            failed.write_text(str(last))
            return [], dict(status=f"unavailable: {last}")
    d = pd.read_csv(path, dtype={"oid": str})
    if not len(d):
        return [], dict(status="empty cone")
    d = d[(d.catflags == 0) & (d.magerr < 0.2)].copy()
    d["sep"] = np.hypot((d.ra - ra) * np.cos(np.radians(dec)), d.dec - dec) * 3600
    near = d.groupby("oid").sep.min().sort_values()
    target = near.index[0] if near.iloc[0] <= 3 else None
    rows = []
    for oid in list(near.index[:4]):
        g = d[d.oid == oid]
        times = to_tcb(g.hjd.to_numpy(float))
        for r, tt in zip(g.itertuples(), times):
            rows.append(dict(source_id=sid, archive="ZTF", object=str(oid),
                             band=r.filtercode, sep_arcsec=float(near[oid]),
                             target=bool(oid == target),
                             t_tcb=float(tt),
                             flux=float(10 ** (-0.4 * r.mag)),
                             flux_error=float(0.921 * r.magerr * 10 ** (-0.4 * r.mag))))
    return rows, dict(objects=int(d.oid.nunique()), target=target)


def followup_stage():
    from asassnV3 import Client

    from analyse import nominations
    n = nominations()
    client, rows, meta = Client(), [], {}
    for _, r in n.iterrows():
        print(r["name"], r.source_id, round(r.period, 5), round(r.power, 3), flush=True)
        entry = {}
        try:
            got, entry["asassn"] = asassn(client, r.source_id, r.ra, r.dec)
            rows += got
        except Exception as e:  # noqa: BLE001
            entry["asassn"] = dict(status=str(e)[:250])
        try:
            got, entry["ztf"] = ztf(r.source_id, r.ra, r.dec)
            rows += got
        except Exception as e:  # noqa: BLE001
            entry["ztf"] = dict(status=str(e)[:250])
        meta[r.source_id] = entry
        print(" ", entry, flush=True)
    d = pd.DataFrame(rows)
    # The full ASAS-SN series are nulls and megabytes of them. What the
    # report needs is the fixed-waveform test for every series, so that
    # summary is what's committed; the cache keeps the raw curves.
    from analyse import _beta, nominations
    tests = []
    lookup = {r.source_id: r for _, r in n.iterrows()}
    for (sid, archive, obj, band), v in d.groupby(
            ["source_id", "archive", "object", "band"]):
        v = v.sort_values("t_tcb")
        y = v.flux.to_numpy(float); med = np.median(y)
        if not np.isfinite(med) or med == 0:
            continue
        r = lookup[sid]
        e = np.hypot(v.flux_error.to_numpy(float) / abs(med), 0.01)
        tests.append(dict(source_id=sid, archive=archive, object=obj, band=band,
                          sep_arcsec=float(v.sep_arcsec.iloc[0]),
                          target=bool(v.target.iloc[0]),
                          **template_test(v.t_tcb.to_numpy(float), y / med - 1, e,
                                          r.period, _beta(r))))
    write_csv(pd.DataFrame(tests), "external_tests.csv",
              ["source_id", "archive", "object", "band"])
    cones = []
    for _, r in n.iterrows():
        q = ("SELECT source_id,ra,dec,phot_g_mean_mag,phot_rp_mean_mag,bp_rp "
             "FROM gaiadr4.gaia_source "
             f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},"
             f"{65/3600})) AND phot_g_mean_mag<19")
        v = tap(q, "crowding")
        v["sep_arcsec"] = np.hypot((v.ra - r.ra) * np.cos(np.radians(r.dec)),
                                   v.dec - r.dec) * 3600
        v["target_id"] = r.source_id
        cones.append(v)
    crowd = pd.concat(cones, ignore_index=True)
    write_csv(crowd, "crowding.csv", ["target_id", "sep_arcsec", "source_id"])
    # The brightest close neighbour gets its own Gaia test. A flat neighbour
    # a few arcseconds away is a better crowding control than any aperture.
    extra = []
    for _, r in n.iterrows():
        v = crowd[(crowd.target_id == r.source_id) & (crowd.sep_arcsec > 1)
                  & (crowd.sep_arcsec < 20)].nsmallest(2, "phot_g_mean_mag")
        if not len(v):
            continue
        curves = photometry(epoch_batches("EPOCH_PHOTOMETRY", list(v.source_id), size=8))
        for z in v.itertuples():
            if z.source_id not in curves:
                continue
            tt, yy, ee = prepare(curves[z.source_id])
            extra.append(dict(source_id=r.source_id, archive="Gaia neighbour",
                              object=z.source_id, band="G",
                              sep_arcsec=float(z.sep_arcsec), target=False,
                              **template_test(tt, yy, ee, r.period, _beta(r))))
    if extra:
        tests = pd.read_csv(HERE / "external_tests.csv", dtype={"source_id": str, "object": str})
        write_csv(pd.concat([tests, pd.DataFrame(extra)], ignore_index=True),
                  "external_tests.csv", ["source_id", "archive", "object", "band"])
    (HERE / "external.json").write_text(
        json.dumps(meta, allow_nan=False, indent=1, sort_keys=True, default=str) + "\n")


# --- TESS forced photometry ---
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS


MAST = "https://mast.stsci.edu/tesscut/api/v0.1"


def sectors(ra, dec):
    path = C / f"tess-sectors-{ra:.5f}-{dec:.5f}.json"
    if not path.exists():
        r = requests.get(MAST + "/sector", params=dict(ra=ra, dec=dec), timeout=90)
        r.raise_for_status()
        path.write_text(r.text)
    return [int(z["sector"]) for z in json.loads(path.read_text())["results"]][:4]


def stamp(sid, ra, dec, sector):
    path = C / f"tess-{sid}-{sector}.fits"
    if path.exists() and path.stat().st_size > 10000:
        return path
    for _ in range(3):
        try:
            r = requests.get(MAST + "/astrocut",
                             params=dict(ra=ra, dec=dec, x=11, y=11, units="px",
                                         sector=sector), timeout=(20, 240))
            r.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                (k,) = [k for k in z.namelist() if k.endswith(".fits")]
                blob = z.read(k)
            assert blob.startswith(b"SIMPLE")
            tmp = path.with_suffix(".tmp")
            tmp.write_bytes(blob)
            tmp.replace(path)
            return path
        except Exception as e:  # noqa: BLE001
            print("tess stamp", sid, sector, str(e)[:120], flush=True)
    return None


def extract(path, ra, dec, sector):
    with fits.open(path) as h:
        t = h[1].data["TIME"].astype(float)  # BTJD, TDB
        cube = h[1].data["FLUX"].astype(float)
        quality = h[1].data["QUALITY"]
        assert h[1].header["BJDREFI"] == 2457000
        x, y = WCS(h[2].header).world_to_pixel_values(ra, dec)
    ok = (quality == 0) & np.isfinite(t) & np.isfinite(cube).all(axis=(1, 2))
    t, cube = t[ok], cube[ok]
    if len(t) < 50:
        return pd.DataFrame()
    a, b = np.indices(cube.shape[1:])

    def psf_flux(cx, cy):
        rr = (a - cy) ** 2 + (b - cx) ** 2
        psf = np.exp(-rr / (2 * 0.7**2))
        psf /= psf.sum()
        sky = np.median(cube[:, rr > 9], axis=1)
        near = rr <= 4
        return ((cube - sky[:, None, None])[:, near] @ psf[near]
                / (psf[near] @ psf[near]))

    rr = (a - y) ** 2 + (b - x) ** 2
    # Trend components come from the corners only, so neither the target
    # nor the offset controls sit inside their own detrending basis.
    ctrl = cube[:, rr > 20]
    ref = ctrl - np.median(ctrl, axis=0)
    pcs = np.linalg.svd(ref, full_matrices=False)[0][:, :3]
    frame = pd.DataFrame(dict(
        t_tcb=Time(t + 2457000, format="jd", scale="tdb").tcb.jd - 2455197.5,
        flux=psf_flux(x, y), control1=psf_flux(x - 3.5, y),
        control2=psf_flux(x, y + 3.5), c1=pcs[:, 0], c2=pcs[:, 1], c3=pcs[:, 2],
        sector=sector))
    med = np.median(frame.flux)
    mad = 1.4826 * np.median(np.abs(frame.flux - med))
    frame = frame[np.abs(frame.flux - med) < 8 * max(mad, 1e-9)]
    # Hourly bins: FFI cadence varies by sector and nothing here needs it raw.
    return frame.groupby(np.floor(frame.t_tcb * 24)).median(numeric_only=True).reset_index(drop=True)


def centroid(path, ra, dec, period, beta):
    """Where does the in-phase signal sit in the stamp?

    Every pixel gets the same trend projection and the fixed Gaia waveform.
    The centroid of the positive amplitudes, and the peak pixel, say whether
    the signal follows the target or a brighter neighbour.
    """
    from models import waveform
    with fits.open(path) as h:
        t = h[1].data["TIME"].astype(float)
        cube = h[1].data["FLUX"].astype(float)
        quality = h[1].data["QUALITY"]
        x, y = WCS(h[2].header).world_to_pixel_values(ra, dec)
    ok = (quality == 0) & np.isfinite(t) & np.isfinite(cube).all(axis=(1, 2))
    t, cube = t[ok], cube[ok]
    times = Time(t + 2457000, format="jd", scale="tdb").tcb.jd - 2455197.5
    a, b = np.indices(cube.shape[1:])
    rr = (a - y) ** 2 + (b - x) ** 2
    ctrl = cube[:, rr > 20]
    pcs = np.linalg.svd(ctrl - np.median(ctrl, axis=0), full_matrices=False)[0][:, :3]
    z = np.column_stack([np.ones(len(times)), (times - times.mean()) / 10, pcs])
    shape = waveform(times, period, beta)
    shape = shape - z @ np.linalg.lstsq(z, shape, rcond=None)[0]
    flat = cube.reshape(len(times), -1)
    flat = flat - z @ np.linalg.lstsq(z, flat, rcond=None)[0]
    amp = (shape @ flat / (shape @ shape)).reshape(cube.shape[1:])
    local = rr <= 9
    amp = np.where(local, amp, 0.0)
    positive = np.clip(amp, 0, None)
    cy = float((positive * a).sum() / positive.sum())
    cx = float((positive * b).sum() / positive.sum())
    peak = np.unravel_index(np.argmax(amp), amp.shape)
    return dict(centroid_offset_px=float(np.hypot(cx - x, cy - y)),
                peak_offset_px=float(np.hypot(peak[1] - x, peak[0] - y)),
                target_x=float(x), target_y=float(y),
                centroid_x=cx, centroid_y=cy)


def tess_stage():
    from analyse import nominations
    n = nominations()
    jobs, meta = [], {}
    for _, r in n.iterrows():
        try:
            secs = sectors(float(r.ra), float(r.dec))
        except Exception as e:  # noqa: BLE001
            secs, meta[r.source_id] = [], dict(status=str(e)[:200])
        meta.setdefault(r.source_id, dict(sectors=secs))
        jobs += [(r.source_id, float(r.ra), float(r.dec), s) for s in secs]
    print("tess stamps", len(jobs), flush=True)
    with ThreadPoolExecutor(6) as pool:
        paths = list(pool.map(lambda j: stamp(*j), jobs))
    rows, centroids = [], []
    lookup = {r.source_id: r for _, r in n.iterrows()}
    from analyse import _beta
    for (sid, ra, dec, sector), path in zip(jobs, paths):
        if path is None:
            continue
        try:
            d = extract(path, ra, dec, sector)
        except Exception as e:  # noqa: BLE001
            print("tess extract", sid, sector, str(e)[:160], flush=True)
            continue
        if len(d):
            d["source_id"] = sid
            rows.append(d)
            r = lookup[sid]
            centroids.append(dict(source_id=sid, sector=sector,
                                  **centroid(path, ra, dec, r.period, _beta(r))))
            print(sid, sector, len(d), flush=True)
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    write_csv(out, "tess.csv.gz", ["source_id", "sector", "t_tcb"])
    write_csv(pd.DataFrame(centroids), "tess_centroids.csv", ["source_id", "sector"])
    (HERE / "tess.json").write_text(json.dumps(meta, indent=1, sort_keys=True) + "\n")


def ps1_stage(fetch=None):
    """The complete two sightlines, before any retrospective quality cut."""
    cols = ("imageID detectID filterID obsTime ra dec psfFlux psfFluxErr "
            "psfMajorFWHM psfQfPerfect psfChiSq").split()
    from analyse import PTB_POS
    frames = []
    for name, (ra, dec) in PTB_POS.items():
        if fetch is None:
            url = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv"
            r = requests.get(url, params=dict(ra=ra, dec=dec, radius=1.25/3600),
                             timeout=(10, 60))
            r.raise_for_status()
            source = io.BytesIO(r.content)
        else:
            source = fetch(name)
        frame = pd.read_csv(source, usecols=cols)[cols]
        assert len(frame) and frame.detectID.is_unique
        frames.append(frame.assign(star=name))
    write_csv(pd.concat(frames), "ptb19-ps1.csv", ["star", "imageID", "detectID"])


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    if stage in ("census", "all"):
        census_stage()
    if stage in ("photometry", "all"):
        photometry_stage()
    if stage in ("screen", "all"):
        screen_stage()
    if stage in ("followup", "all"):
        followup_stage()
        tess_stage()
    if stage in ("ps1", "all"):
        ps1_stage()
