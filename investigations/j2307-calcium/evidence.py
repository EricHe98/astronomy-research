"""Assemble an auditable numerical record, including weak spectra and brighter interlopers."""

import json
import sys
from pathlib import Path

import gas_models
import numpy as np
import pandas as pd
from gas_archive import S, sources
from gas_blind import extract
from gas_lines import C, test
from gas_measure import fields, shifts, summary
from gas_models import MODELS, windows
from gas_source import LABELS, MJD, D, P, dec, hashes, ra, sha, spectra

OUT = Path(__file__).with_name("evidence.json")
CASES = [
    "main",
    "scramble",
    "weak_Pa14",
    "triplet_only",
    "noise_x1.5",
    "linear_continuum",
    "LSF_x1.35",
]


def compact(a):
    if isinstance(a, (np.ndarray, np.generic)):
        return compact(a.tolist())
    if isinstance(a, dict):
        return {str(k): compact(v) for k, v in a.items()}
    if isinstance(a, (list, tuple)):
        return [compact(v) for v in a]
    if isinstance(a, float):
        if not np.isfinite(a):
            raise ValueError("nonfinite result")
        return float(f"{a:.8g}")
    return a


def local_line(data, l):
    # Local net signal only. Absorption may hide weak emission.
    w, y, iv, _ = data
    v = C * (w / l - 1)
    ok = (abs(v) < 1800) & np.isfinite(y + iv) & (iv > 0)
    side = ok & (abs(v) > 950)
    weights = np.minimum(iv, np.quantile(iv[side], 0.9))
    X = np.stack([np.ones(len(w)), v / 1000], 1)
    B = X[side].T * weights[side]
    cov = np.linalg.inv(B @ X[side])
    cont = X @ cov @ (B @ y[side])
    q = ok & (abs(v) < 730)
    dl = np.gradient(w)[q]
    ew = dl @ (y[q] / cont[q] - 1)
    grad = (dl * y[q] / cont[q] ** 2) @ X[q]
    noise = max(1.0, np.std((y[side] - cont[side]) * np.sqrt(weights[side]), ddof=2))
    err2 = noise**2 * ((dl**2 / cont[q] ** 2 / weights[q]).sum() + grad @ cov @ grad)
    return [ew, np.sqrt(err2 + (0.03 * dl.sum()) ** 2)]


def calcium_k(data):
    """Retrospective net absorption near Ca K (vacuum Å), positive for absorption."""
    w, flux, iv, mask = data
    x = w - 3934.777
    # Avoid He I 3926 and the H epsilon / Ca H complex. Use pixel overlaps.
    from gas_measure import edges

    b = edges(x)
    width = np.maximum(0.0, np.minimum(4, b[1:]) - np.maximum(-4, b[:-1]))
    ok = (iv > 0) & np.isfinite(flux + iv)
    use = ok & (width > 0)
    dl = width[use]
    if dl.sum() < 7.5:
        return dict(coverage_A=dl.sum(), usable=False)

    def fit(left, right):
        side = ok & (((x >= -left) & (x < -14)) | ((x > 10) & (x <= right)))
        assert (side & (x < 0)).sum() >= 5 and (side & (x > 0)).sum() >= 5
        X = np.column_stack((np.ones(len(x)), x))
        B = X[side].T * iv[side]
        cov = np.linalg.inv(B @ X[side])
        c = X @ (cov @ (B @ flux[side]))
        assert np.min(c[use]) > 0
        scale = max(1., np.sqrt(np.sum((flux[side]-c[side])**2 * iv[side]) / (side.sum()-2)))
        ew = dl @ (1 - flux[use] / c[use])
        grad = (dl * flux[use] / c[use]**2) @ X[use]
        var = ((dl/c[use])**2 / iv[use]).sum() + grad @ cov @ grad
        return ew, scale * np.sqrt(var)

    ew, err = fit(27, 23)
    variants = [fit(24, 19)[0], fit(31, 26)[0]]
    systematic = max(abs(ew - a) for a in variants)
    floor = 0.02 * abs(dl.sum() - ew)
    sigma = np.hypot(err, np.hypot(systematic, floor))
    return dict(usable=True, coverage_A=dl.sum(), ew_A=ew, sigma_A=sigma,
                noise_A=err, floor_A=floor, alternatives_A=variants,
                flagged_pixels=int(np.count_nonzero(mask[use])), upper3_A=max(ew, 0)+3*sigma)


def bins(r, fit):
    # Common 120 km/s bins. Predict the same mask and inverse-variance average as the data.
    out = []
    for j in range(4):
        row = []
        for v in range(-660, 661, 120):
            idx = np.flatnonzero((r["j"] == j) & (r["v"] >= v - 60) & (r["v"] < v + 60))
            if not len(idx):
                continue
            cov = r["cov"][np.ix_(idx, idx)]
            w = 1.0 / np.diag(cov)
            w /= w.sum()
            row.append(
                [v, len(idx), w @ r["y"][idx], np.sqrt(w @ cov @ w)]
                + [
                    w @ np.asarray(fit[k]["prediction"])[idx]
                    for k in ("annulus", "single", "triplet", "paschen") if fit is not None
                ]
            )
        out.append(row)
    return out


def shoulder(data, inflation):
    # Retrospective non-parametric check, not a second independent discovery test.
    from gas_measure import region

    r = region(data)
    v, y, cov = r["v"], r["y"], r["cov"]

    def row(mask):
        b = mask / np.diag(cov)
        return b / b.sum()

    A = np.stack([row(a) for a in [(v < -220) & (v > -550), abs(v) < 120, (v > 220) & (v < 550)]])
    d = (A[0] + A[2]) / 2 - A[1]
    return dict(blue_center_red=A @ y, contrast=d @ y, error=inflation * np.sqrt(d @ cov @ d))


def visit(data, fit):
    q = summary(data)
    u = shifts(data)
    z = np.array([s for s in u.values() if s is not None])
    inflate = max(np.std(z, ddof=1), 1.0)
    r = windows(data)
    pa = r["j"] == 3
    dl = r["dl"] * pa
    diff = r["dl"] * (~pa) / 3.0 - dl
    # Compare at Pa14 using exactly the same continuum fit as the other three windows.
    q.update(
        ca_k_absorption=calcium_k(data),
        shoulders=shoulder(data, inflate),
        offsets=u,
        scatter_floor=inflate,
        empirical_score=q["z"] / inflate,
        full_error=np.hypot(q["combined_error"], q["sigma"] * np.sqrt(inflate**2 - 1)),
        pa14=[dl @ r["y"], np.sqrt(dl @ r["cov"] @ dl)],
        contrast=[diff @ r["y"], np.sqrt(diff @ r["cov"] @ diff)],
        halpha=local_line(data, 6564.62),
        helium=local_line(data, 5877.25),
        bins=bins(r, fit),
    )
    return q


def location():
    out = {}
    for key, cols in {
        "gaia": "source_id parallax parallax_error tentative_parallax_bias pmra pmdec ruwe ipd_frac_multi_peak phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag",
        "ls": "type flux_g flux_r flux_i flux_z flux_w1 flux_ivar_w1 flux_w2 flux_ivar_w2 fracflux_w1 fracflux_w2",
        "las": "epoch yapermag3 yapermag3err japermag3 japermag3err",
        "catwise": "w1mpro w2mpro w1sigmpro w2sigmpro",
    }.items():
        t = pd.read_csv(P / (key + ".csv"), dtype={"source_id": str}).copy()
        t["separation_arcsec"] = np.hypot((t.ra - ra) * np.cos(np.deg2rad(dec)), t.dec - dec) * 3600
        out[key] = t.nsmallest(2, "separation_arcsec")[
            ["ra", "dec", "separation_arcsec"] + cols.split()
        ].to_dict("records")
    g = out["gaia"][0]
    assert g["source_id"] == "2651256614304360576"
    t = pd.read_csv(D.parent / "desi.csv.gz", low_memory=False)
    u = t[t.designation == "Gaia DR3 " + g["source_id"]]
    assert len(u) == 1
    star = u.iloc[0]
    out["swan"] = star[
        "WDJname specType specType_confidence model TEFF TEFF_err LOGG LOGG_err mass distance distance_err EBminusV RV RV_error".split()
    ].to_dict()
    from gas_source import DAILY, OLD, fits

    out["sdss_subclass"] = {}
    for file in [S / sources(OLD[1])[0], *(P / row[0] for row in DAILY)]:
        with fits.open(file) as h:
            r = h[2].data[0]
            out["sdss_subclass"][str(r["MJD"])] = r["SUBCLASS"].strip()
    assert out["sdss_subclass"] == {"55478": "CV", "59847": "WDcooler", "60612": "CV"}
    p = g["parallax"]
    e = g["parallax_error"]
    # Show sensitivity to the archive's tentative parallax bias separately.
    distances = np.array(
        [1000 / (p + e), 1000 / p, 1000 / (p - e), 1000 / (p - g["tentative_parallax_bias"])]
    )
    out["pc"] = distances
    out["light_year"] = distances * 3.26156
    out["uncorrected_MG"] = g["phot_g_mean_mag"] - 5 * np.log10(distances / 10)
    return out


def parameters(annulus, mass):
    # Inclination unknown. Show r/sin^2(i), P/sin^3(i) at the adopted mass.
    return {
        k: dict(
            solar_radii=1.3271244e11 * mass / (695700 * np.array(annulus[k])[::-1] ** 2),
            minutes=2 * np.pi * 1.3271244e11 * mass / (60 * np.array(annulus[k])[::-1] ** 3),
        )
        for k in ["outer", "inner"]
    }


def survey():
    from gas_results import calibrated, pilot, result

    t, a, old, current, inj = pilot()
    s = result("survey")
    candidates = s[s.flag].sort_values("score", ascending=False).copy()
    for c in ["source_id", "sdss_id"]:
        candidates[c] = candidates[c].astype(str)
    cols = "tag source_id sdss_id score wing sum_ew strict".split()
    standards = t[t["sample"] != "comparison"][
        ["known", "key", "eligible", "score", "flag", "strict"]
    ].sort_values("key")
    from gas_lines import OFFSETS

    return dict(
        calibrated=calibrated(),
        spectra=len(s),
        usable=int(s.eligible.sum()),
        flags=candidates[cols].to_dict("records"),
        known=standards.to_dict("records"),
        control_n=len(a),
        control_hits=int(a.flag.sum()),
        shifted={
            str(d): [int(s[f"offset{d:+.0f}_eligible"].sum()), int(s[f"offset{d:+.0f}_flag"].sum())]
            for d in OFFSETS
            if d
        },
        injected=[
            dict(ew=ew, bright=b, n=len(g), recovered=int(g.hit.sum()))
            for (ew, b), g in inj.groupby(["ew", "bright"])
        ],
        sha256={
            x: sha(D / x)
            for x in (
                "legacy_spectra.tsv",
                "pilot_spectra.tsv",
                "pilot_scores.csv",
                "pilot_injections.csv",
                "survey_spectra.tsv",
                "survey_scores.csv",
            )
        },
    )


def alignment():
    """Register each Astra visit to its BOSS daily spectrum without using the triplet."""
    from gas_source import astra_visits

    result = {}
    for name, daily, visit_data in zip(
        LABELS[-2:], list(spectra())[-2:], astra_visits(), strict=True
    ):
        w, y, iv, _ = daily
        W, Y, I, m = visit_data
        shifts = {}
        for lo, hi in [(4000, 5500), (6400, 6720), (8450, 8740)]:
            ok = np.isfinite(I + Y) & (I > 0) & (W > lo) & (W < hi)
            # Match even noise features. These reductions share photons.
            speeds = np.arange(-850, 851)

            def cost(v):
                x = W[ok] * (1.0 + v / C)
                a = np.interp(x, w, iv) > 0
                return np.nanmedian(np.abs((np.interp(x, w, y) - Y[ok]) * np.sqrt(I[ok]))[a])

            errors = np.array([cost(v) for v in speeds])
            k = np.argmin(errors)
            shifts[str(lo)] = [int(speeds[k]), errors[k], errors[850]]
        corrected = (W * (1.0 + shifts["4000"][0] / C), Y, I, m)
        result[name] = dict(
            speeds_and_costs=shifts,
            astra_unshifted_grid=summary(visit_data)["total"],
            astra_registered_blue=summary(corrected)["total"],
            native=summary(daily)["total"],
        )
    return result


def build(full):
    t = location()
    checks = {key: json.loads((P / ("fit_" + key + ".json")).read_text()) for key in CASES}
    analysis_sha = gas_models.source_hash()
    assert all(c.pop("source_sha") == analysis_sha for c in checks.values())
    epochs = {}
    for mjd, key, data in zip(MJD, LABELS, spectra(), strict=True):
        models = checks["main"]["epochs"][key]
        q = visit(data, models)
        q["MJD"] = mjd
        q["orbit_scale"] = parameters(models["annulus"], t["swan"]["mass"])
        for v in models.values():
            v.pop("prediction", None)
        epochs[key] = q
        print(
            key,
            np.round(
                [q[x] for x in ["empirical_score", "total", "full_error"]]
                + q["pa14"]
                + q["halpha"]
                + q["helium"],
                2,
            ),
        )
    controls = fields()
    for key, rows in controls.items():
        vals = np.array([v for v in rows.values() if v is not None])
        if len(vals):
            print(
                key,
                len(vals),
                np.round([vals[:, 0].max(), vals[:, 4:].min(1).max(), np.std(vals[:, 0])], 2),
            )
    files = hashes()
    for k in controls["Sloan"]:
        f = S / sources(k)[0]
        files[f.name] = sha(f)
    s = test(*extract("70865248", "apo25m")[:3])
    record = dict(
        schema=3,
        profile_statistic="gain_chi2 = chi2(null) - minimum chi2 on sampled shapes with free nonnegative strength. delta_chi2 = rival minus annulus.",
        subsets=dict(strong=[2010, 2021, 2022], strong_unselected=[2010, 2021], weak=[2000, 2015, 2024]),
        analysis_sha=analysis_sha,
        alignment=alignment(),
        selection_spectrum=s,
        input_sha256=files,
        astrometry_and_prior=t,
        epochs=epochs,
        bin_columns="center_km_s count fractional_excess sigma annulus single triplet paschen",
        bin_order="Ca8500 Ca8544 Ca8665 Pa14",
        conditional_models=MODELS,
        quantiles=[0.025, 0.16, 0.5, 0.84, 0.975],
        profiles=checks,
        control_columns="positive_score contrast_score EW_or_sky_flux SNR first middle last",
        controls=controls,
    )
    if full:
        record["survey"] = survey()
    return compact(record)


def readable(x, level=0):
    """Keep each control fibre and each plotted bin on one reviewable line."""
    short = json.dumps(x, ensure_ascii=False, allow_nan=False)
    if len(short) <= 150 or not isinstance(x, (dict, list)):
        return short
    if isinstance(x, dict):
        left, right = "{", "}"
        parts = [
            json.dumps(k, ensure_ascii=False) + ": " + readable(v, level + 1) for k, v in x.items()
        ]
    else:
        left, right = "[", "]"
        parts = [readable(v, level + 1) for v in x]
    pad = "  " * level
    return left + "\n" + ",\n".join(pad + "  " + v for v in parts) + "\n" + pad + right


if __name__ == "__main__":
    full = "--full" in sys.argv
    a = build(full)
    path = OUT if full else P / "target.json"
    path.write_text(
        readable(a) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(path, sha(path))
