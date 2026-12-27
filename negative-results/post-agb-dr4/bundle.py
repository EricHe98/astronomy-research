"""Package sufficient data for a network-free replay. No pixel data needed downstream."""

import gzip
import json

import numpy as np
import pandas as pd

from gaia import C, S, batch, fields, gaia


def encode(value):
    return gzip.compress(
        json.dumps(
            value, allow_nan=False, sort_keys=True, separators=(",", ":")
        ).encode(),
        mtime=0,
    )


def vector(x):
    return np.array(str(x).strip("()").split(","), float)


def along(t):
    rows = []
    for z in t.itertuples():
        ok = np.array(
            [u.strip() == "true" for u in str(z.used_by_agis_al).strip("()").split(",")]
        )
        if not ok.any():
            continue
        a = vector(z.centroid_pos_al)
        sig = vector(z.centroid_pos_error_al)
        theta = vector(z.scan_pos_angle)
        dt = (vector(z.obs_time_tcb) + z.obs_time_bary_corr) / 86400e9
        ok &= np.isfinite(a + sig + theta + dt + z.parallax_factor_al) & (sig > 0)
        if not ok.any():
            continue

        def m(x, mask=ok):
            return np.median(x[mask])

        rows.append(
            [
                m(dt),
                m(theta),
                z.parallax_factor_al,
                m(a),
                max(0.05, m(sig) / np.sqrt(ok.sum())),
            ]
        )
    return np.round(sorted(rows), 9).tolist()


def epoch(sid, k):
    p = C / f"{k}{sid}.csv.gz"
    if not p.exists():
        return [], []
    t = pd.read_csv(p, dtype={"source_id": str})
    assert set(t.source_id) == {sid}
    if k == "ph":
        u = (
            t[(t.g_n_obs > 0) & (t.g_flux_over_error > 0)][["g_obs_time", "g_mag"]]
            .dropna()
            .sort_values("g_obs_time")
        )
        u = u.groupby((u.g_obs_time.diff() > 0.001).cumsum()).median()
    else:
        u = (
            t[(t.rv_validity_flag.eq(True)) & (t.radial_velocity_error > 0)][
                ["obs_time_rv", "radial_velocity", "radial_velocity_error"]
            ]
            .dropna()
            .sort_values("obs_time_rv")
        )
    return u.round(9).values.tolist(), sorted(t["product"].unique())


def gaia_pack():
    ast = batch("EPOCH_ASTROMETRY")
    assert set(ast.source_id) == set(S.dr4)
    sources = gaia("gaia_source")
    for k in ("all_source_rvs", "all_source_flags"):
        sources = sources.merge(gaia(k), on="source_id", how="left", validate="1:1")
    # Use the same single-star solution for every row. gaia_source
    # suppresses several statistics when a preferred orbit replaces it.
    agis = gaia("all_source_astrometry")
    sources = sources.drop(
        columns=[
            "ruwe",
            "astrometric_excess_noise",
            "ipd_gof_harmonic_amplitude",
            "ipd_frac_multi_peak",
            "astrometric_gof_al",
            "astrometric_n_good_obs_al",
        ]
    )
    sources = sources.merge(
        agis.drop(columns=["ra", "dec", "pmra", "pmdec", "ref_epoch"]),
        on="source_id",
        suffixes=("", "_single"),
        validate="1:1",
    )
    assert set(sources.source_id) == set(S.dr4)
    cat = {
        a["source_id"]: a
        for a in sources.astype(object).where(sources.notna(), None).to_dict("records")
    }
    rows = {}
    keys = "source_id solution_type subtype period period_error eccentricity eccentricity_error gof significance inclination inclination_error semi_major_axis semi_major_axis_error semi_amplitude_primary semi_amplitude_primary_error acceleration_ra acceleration_dec derivative_acceleration_ra derivative_acceleration_dec parallax parallax_error flags center_of_mass_velocity t_periastron arg_periastron velocity_scan_angle_cosine1 velocity_scan_angle_sine1".split()
    for k in fields:
        if k.startswith("nss_"):
            a = gaia(k)
            selected = keys
            if k == "nss_multiple_orbits":
                selected = keys + "period2 period2_error eccentricity2 eccentricity2_error semi_amplitude_primary2 semi_amplitude_primary2_error".split()
            rows[k] = json.loads(
                a[[x for x in selected if x in a]].to_json(
                    orient="records", double_precision=15
                )
            )
    stars = {}
    for s in S.itertuples():
        i = s.dr4
        g, ph = epoch(i, "ph")
        vel, rv = epoch(i, "rv")
        assert g and (rv or cat[i]["rv_nb_transits"] == 0), i
        stars[s.wd] = dict(
            g=g,
            vel=vel,
            products=ph + rv,
            al=along(ast[ast.source_id == i]),
            cat=cat[i],
        )
    return dict(stars=stars, nss=rows)


def ir_pack(n):
    from pathlib import Path

    from astropy.table import Table

    d = pd.read_csv(C / n / "fits.csv").set_index("id")
    assert d.index.is_unique
    products = {}
    for release in ("dr1", "qr3"):
        t = Table.read(
            C / n / (release + "_gaia.xml"), format="votable", use_names_over_ids=True
        )
        for a in t:
            key = Path(str(a["access_url"])).stem
            products.setdefault(key, [release, float(a["t_min"]), float(a["t_max"])])
    assert set(d.index) <= products.keys()
    # A vetoed source has no released spectrum. Preserve flag counts and
    # neighbourhood leakage diagnostics, never the clipped target flux.
    cols = "start end mjd det wl status overflow bloom fullsample finast truncated power nref corr nclose leak_flux neighbours transfer".split()
    if not d.status.eq("saturated").any():
        cols += " flux err wide jitter".split()
    cols = [k for k in cols if k in d]
    fit = d[cols].astype(object).where(d[cols].notna(), None)
    return dict(inventory=products, frames=fit.to_dict("split", index=True))


if __name__ == "__main__":
    from archive import names
    from spectra import response

    d = gaia_pack()
    d["rsr"] = response()
    for n in names:
        d["stars"][n]["ir"] = ir_pack(n)
    with open("epochs.json.gz", "wb") as f:
        f.write(encode(d))
