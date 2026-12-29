"""Check predicted relative velocities and the width of unresolved absorption lines."""

import io

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from motion import ellipse
from obtain import C, retrieve, tap, vec
from pulses import FOLLOW


def get(d):
    ids = ",".join(d[d.KIC.isin(FOLLOW)].source_id)

    def table(typ):
        raw = retrieve(
            typ,
            "https://gea.esac.esa.int/data-server/data",
            {
                "RETRIEVAL_TYPE": typ,
                "ID": ids,
                "RELEASE": "Gaia DR4",
                "FORMAT": "csv",
                "DATA_STRUCTURE": "DATAMODEL_GAIA",
                "VALID_DATA": "false",
            },
            b"source_id",
        )
        return pd.read_csv(io.BytesIO(raw), dtype={"source_id": str, "transit_id": str})

    a = table("EPOCH_PARAMETERS_RVS_SINGLE")
    b = table("EPOCH_SPECTRUM_RVS")
    x = a.merge(
        b,
        on=["source_id", "transit_id"],
        how="outer",
        validate="one_to_one",
        suffixes=("", "_s"),
    )
    assert set(x.source_id) == set(ids.split(","))
    assert np.allclose(x.obs_time_rv, x.obs_time_rv_s, rtol=0, atol=1e-6)
    return x.merge(d[["KIC", "source_id"]], validate="many_to_one").sort_values(
        ["KIC", "obs_time_rv"]
    )


def broad(a, smooth=3):
    wave = 846 + np.arange(961) * 0.025
    j = (wave > 847) & (wave < 869)
    flux = np.stack(a.flux.map(vec))[:, j]
    error = np.stack(a.flux_error.map(vec))[:, j]
    ref = gaussian_filter1d(np.nanmedian(flux, axis=0), smooth)
    step = 299792.458 * 0.025 / wave[j]
    slope = np.gradient(ref) / step
    curvature = np.gradient(slope) / step
    design = np.c_[np.ones(len(ref)), wave[j] - 858, ref - 1, -slope, curvature / 2]
    rows = []
    for y, s in zip(flux, error):
        ok = np.isfinite(y + s) & (s > 0)
        f = design[ok] / s[ok, None]
        b = np.linalg.lstsq(f, (y - ref)[ok] / s[ok], rcond=None)[0]
        cov = np.linalg.inv(f.T @ f)
        rows.append([b[-2], b[-1] - b[-2] ** 2, np.sqrt(cov[-1, -1])])
    return np.asarray(rows)


def relative(t, r):
    # Symmetric derivative of the line-of-sight orbit, km/s.
    return (
        (ellipse(t + 0.005, r)[1] - ellipse(t - 0.005, r)[1])
        * (r.a1 + r.a2)
        * 299792.458
        / (0.01 * 86400)
    )


def packet(d):
    from astropy.time import Time

    rows = []
    for k, g in get(d).groupby("KIC"):
        a = g[g.rv_validity_flag & ~g.is_contaminated].copy()
        # obs_time_rv already includes the light-time correction.
        a["t"] = (
            Time(2455197.5, a.obs_time_rv.to_numpy(), format="jd", scale="tcb").tdb.jd
            - 2450000
        )
        for s in [3, 6]:
            a[["shift" + str(s), "width" + str(s), "sigma" + str(s)]] = broad(a, s)
        rows.append(
            a[
                [
                    "KIC",
                    "transit_id",
                    "t",
                    "radial_velocity",
                    "radial_velocity_error",
                    "shift3",
                    "width3",
                    "sigma3",
                    "shift6",
                    "width6",
                    "sigma6",
                ]
            ]
        )
    return pd.concat(rows, ignore_index=True)


def catalogue(d):
    """Every Murphy binary, including the failed DR3→DR4 match."""
    from obtain import GIANT

    rows = d.loc[~d.KIC.isin(GIANT), ["KIC", "source_id", "dr3_source_id"]]
    # Query the unchanged identifier as a check for the one unmapped target.
    # Keep its DR4 identifier missing unless there is a probable association.
    ids = ",".join(rows.source_id.fillna(rows.dr3_source_id.astype(str)))
    available = set(rows.source_id.dropna())

    def get(name):
        table = tap(f"SELECT * FROM gaiadr4.{name} WHERE source_id IN ({ids})")
        assert set(table.source_id) <= available
        return table

    for name in (
        "nss_two_body_orbit_supp", "nss_acceleration_astro_supp",
        "nss_non_linear_spectro", "nss_masses_supp", "rvs_two_body_orbit",
    ):
        assert get(name).empty, name
    n = get("nss_two_body_orbit")
    m = get("nss_masses")
    many = get("nss_multiple_orbits")
    acc = get("nss_acceleration_astro")
    cols = "source_id,bp_rp,ruwe,radial_velocity,rv_nb_transits,parallax,ipd_frac_multi_peak"
    g = tap(f"SELECT {cols} FROM gaiadr4.gaia_source WHERE source_id IN ({ids})")
    assert set(g.source_id) == available
    keys = [
        "source_id",
        "solution_type",
        "flags",
        "period",
        "period_error",
        "eccentricity",
        "eccentricity_error",
        "inclination",
        "inclination_error",
        "semi_major_axis",
        "semi_major_axis_error",
        "parallax",
        "semi_amplitude_primary",
        "semi_amplitude_primary_error",
    ]
    bounds = [
        "source_id",
        "combination_method",
        "m1",
        "m1_lower",
        "m1_upper",
        "m2",
        "m2_lower",
        "m2_upper",
        "fluxratio_lower",
        "fluxratio_upper",
        "flag",
    ]
    where = []
    for label, records in [("two_body", n), ("multiple", many), ("acceleration", acc)]:
        part = records.reindex(columns=keys).copy()
        # Preserve the long decimal bitset, including after the left join.
        part["flags"] = records["flags"].map(str)
        part["table"] = label
        where.append(part)
    ast = pd.concat(where, ignore_index=True)
    out = (
        rows[["KIC", "source_id"]]
        .merge(ast, how="left", validate="one_to_one")
        .merge(m[bounds], how="left", validate="one_to_one")
        .merge(g, how="left", on="source_id", suffixes=("", "_source"), validate="one_to_one")
    )
    assert len(out) == 24 and out.solution_type.count() == 10
    return out


def compare(r, rv):
    a = rv[rv.KIC == r.KIC]
    v = relative(a.t.to_numpy(), r)
    lab, ix = np.unique(np.floor((a.t - a.t.min()) / 91.3125), return_inverse=True)
    rng = np.random.default_rng([106, int(r.KIC)])
    flips = rng.choice([-1, 1], (len(lab), 4096))[ix]

    def test(p, y, err, one=False):
        w = 1 / err.to_numpy() ** 2
        p = p - np.average(p, weights=w)
        u = y.to_numpy() - np.average(y, weights=w)
        b = (p * w) / (p @ (p * w))
        value = b @ u
        # Intercept and slope are orthogonal in this parameterization.
        sims = (b * u) @ flips
        count = (
            np.sum(sims >= value - 1e-10)
            if one
            else np.sum(abs(sims) >= abs(value) - 1e-10)
        )
        return value, count

    return np.array(
        [
            test(v, a.radial_velocity, a.radial_velocity_error),
            test(v, a.shift3, a.radial_velocity_error),
            test(v * v, a.width3, a.sigma3, True),
            test(v * v, a.width6, a.sigma6, True),
        ]
    )


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    d = pd.read_csv("orbits.csv", dtype={"source_id": str})
    for name, x in [("velocities", packet(d)), ("published", catalogue(d))]:
        text = x.to_csv(index=False, float_format="%.13g", lineterminator="\n")
        path = C / (name + ".csv")
        path.write_text(text, encoding="utf8")
        from pathlib import Path

        out = Path(name + ".csv")
        if args.write:
            with out.open("x", encoding="utf8", newline="") as f:
                f.write(text)
        assert out.read_text(encoding="utf8") == text
        print(name, len(x), "rows reproduced")
