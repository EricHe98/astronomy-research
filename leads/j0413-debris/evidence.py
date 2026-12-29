"""Recompute the J0413 evidence and retain the survey selection separately."""

import hashlib
import json
import sys
from pathlib import Path


def offline():
    """Rebuild the plotted optical bin and the infrared test without the acquisition stack."""
    import runpy

    import numpy as np
    import pandas as pd
    from numpy.testing import assert_allclose as close

    if not __debug__:
        raise RuntimeError("Run without -O to enable all checks.")
    doc = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    survey = doc["survey"]
    assert survey["usable"] == 16666 and len(survey["flags"]) == 17
    assert survey["flags"][12]["source_id"] == "3297624010960666624"

    a = {k: np.asarray(v) for k, v in doc["optical"]["profiles"]["main"]["axis"].items()}
    panel = doc["retrospective"]["spike"]["coadd"]["panel_b"]
    spike = np.argmin(abs(a["w"] - 8554.605))
    assert abs(a["w"][spike] - 8554.605) < .01
    keep = (a["j"] < 3) & (a["v"] >= 240) & (a["v"] < 360)
    for name in ("full", "dropped"):
        wt = keep / np.diag(a["cov"])
        wt /= wt.sum()
        close([1 + wt @ a["y"], np.sqrt(wt @ a["cov"] @ wt)],
              [panel[name]["flux"], panel[name]["error"]], rtol=1e-7)
        keep[spike] = False

    spx = doc["spherex"]
    images = pd.DataFrame(spx["images"])
    assert len(images) == 382 and images.file.is_unique
    b = images[images.status == "ok"].copy()
    assert len(b) == 369
    b["season"] = np.searchsorted([61055, 61240], b.mjd)
    b["channel"] = np.searchsorted([1.12, 1.64, 1.90, 2.15, 2.45, 2.85, 3.27, 3.82, 4.42], b.wl)
    for (_, frame), ref in zip(b.groupby("channel"), spx["bins"], strict=True):
        assert len(frame) == ref["n"] and (frame.refs == 0).sum() == ref["unregistered"]
        w = frame.error**-2
        mean = w @ frame.flux / w.sum()
        formal = w.sum()**-.5
        scatter = formal * np.sqrt(w @ (frame.flux - mean)**2 / (len(frame)-1))
        noise = max(formal, scatter, np.sqrt(np.mean(np.square(ref["blank"]))), ref["jack"])
        psf = np.max(abs(mean - np.array(ref["variants"])))
        close([mean, formal, scatter, np.hypot(noise, psf)],
              [ref["mean"], ref["formal"], ref["scatter"], ref["total"]], rtol=1e-7)

    # Same sky exposure in D1 and D4, including a pair with differing processing tags.
    b["stamp"] = b.file.str.replace(r"D[1-6]_spx.*", "", regex=True)
    blue, red = [b[b.det == k].set_index("stamp") for k in (1, 4)]
    assert blue.index.is_unique and red.index.is_unique
    common = blue.index.intersection(red.index)
    blue, red = blue.loc[common], red.loc[common]
    assert len(common) == 64 and (blue.mjd == red.mjd).all()
    assert blue.refs.min() >= 1 and red.refs.min() >= 1
    assert (blue.season == red.season).all()
    anchor = [q["star"][5] / q["star"][0] for q in doc["forecast"]]
    close([min(anchor), max(anchor)], [.18430, .20216], atol=.00001)
    ratio = .40
    diff = red.flux - ratio * blue.flux
    wt = 1 / (red.error**2 + (ratio * blue.error)**2)
    print("D4 minus 0.40 D1 (µJy), nominal and adverse 20% calibration")
    estimates = []
    for k in (None, 0, 1, 2):
        use = (blue.season == k) if k is not None else np.ones(len(common), dtype=bool)
        w = wt[use]
        nominal = np.average(diff[use], weights=w)
        stressed = np.average(.8*red.flux[use] - 1.2*ratio*blue.flux[use], weights=w)
        print(k, len(w), round(nominal, 3), round(stressed, 3))
        estimates.append([nominal, stressed])
    close(estimates, [[73.541, 38.991], [72.326, 39.565], [79.057, 39.496],
                      [70.836, 37.510]], atol=.001)
    print("Formal error of the weighted difference", wt.sum()**-.5)
    runpy.run_path(str(Path(__file__).with_name("figure.py")))
    print("PASS: suspect pixel, ten SPHEREx channels, same-exposure colours and figure")


if __name__ == "__main__" and "--offline" in sys.argv:
    offline()
    sys.exit(0)


import gas_models
import gas_motion
import gas_sed
import gas_spx
import gas_time
import numpy as np
import pandas as pd
from astropy.io import fits
from gas_measure import fixed_control, summary
from gas_sample import D, sha
from gas_spx import P
from scipy.special import expit
from source import BOSS, hashes

OUT = Path(__file__).with_name("evidence.json")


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
        return float(f"{a:.10g}")
    return a


def cached(name, files, fn):
    key = hashlib.sha256()
    for file in files:
        path = Path(__file__).with_name(file) if isinstance(file, str) else file
        key.update(
            path.read_text(encoding="utf-8").encode()
            if path.suffix == ".py"
            else sha(path).encode()
        )
    path = P / f"{name}_{key.hexdigest()[:18]}.json"
    if not path.exists():
        path.write_text(json.dumps(compact(fn()), allow_nan=False))
    return json.loads(path.read_text())


def unpack(h):
    d = h.data
    return (
        10 ** d["loglam"].astype(float),
        d["flux"].astype(float),
        d["ivar"].astype(float),
        d["or_mask"],
    )


def lines(data):
    from scipy.optimize import least_squares

    w, y, iv, _ = data
    out = {}
    # Local continuum only. Positive EW denotes absorption here.
    for kind, center, core, window in [
        ("CaK", 3934.78, 7, 23),
        ("CaH_He_H", 3969.59, 7, 21),
        ("He4472", 4472.74, 3.8, 23),
        ("Mg4482", 4482.4, 3.6, 22),
        ("He4714", 4714.5, 4, 20),
        ("HeII4687", 4687.0, 7.0, 23),
        ("He4923", 4923.3, 7, 23),
        ("He5017", 5017.0, 7.0, 23),
        ("Hb", 4862.68, 7, 23),
        ("Ha", 6564.61, 9, 28),
        ("He5877", 5877.25, 9, 27),
        ("He6679", 6679.99, 7, 23),
    ]:
        results = []
        for span in [window, window * 0.8, window * 1.27]:
            m = (abs(w - center) < span) & (iv > 0)
            v, f, wt = w[m] - center, y[m], iv[m]
            a = abs(v) < core
            side = abs(v) > 1.4 * core
            if kind == "Mg4482":
                side &= (v < -17) | (v > 1.4 * core)
            if kind == "He4472":
                side &= (v > 16) | (v < -1.4 * core)
            if kind == "He5877":
                side &= (v < 0) | (v > 18)
            x = np.column_stack([np.ones(len(v)), v])
            cov = np.linalg.inv((x[side].T * wt[side]) @ x[side])
            model = x @ cov @ (x[side].T @ (wt[side] * f[side]))
            scale = max(
                1.0, np.sqrt(np.sum(wt[side] * (f[side] - model[side]) ** 2) / (side.sum() - 2))
            )
            dy = 1 - f / model
            dl = np.gradient(w)[m] * a
            ew = dl @ dy
            grad = (dl * f / model**2) @ x
            noise = scale * np.sqrt((dl / model) ** 2 @ (1 / wt) + grad @ cov @ grad)
            results.append([ew, noise])
        r = np.array(results)
        out[kind] = dict(
            center=center,
            half_window=core,
            ew=r[0, 0],
            sigma=np.hypot(r[:, 1].max(), max(abs(r[:, 0] - r[0, 0]))),
            variants=r,
        )
        if kind in ["CaK", "Mg4482", "Ha", "He4472"]:
            # Store native pixels used in the display, normalized to the wide sideband fit.
            a = abs(v) < (13 if kind != "Mg4482" else 5)
            out[kind].update(
                w=v[a] + center, flux=1 - dy[a], error=scale / (np.sqrt(wt[a]) * model[a])
            )
        if kind == "CaK":

            def loss(x, free):
                b, s, A, t = x[:4]
                width = x[-1] if free else 1.35
                return (
                    (f - b - s * v + A * np.exp(-0.5 * ((v - t) / width) ** 2))
                    * np.sqrt(wt)
                    / scale
                )

            # 1.35 A is deliberately broader than either tabulated instrumental estimate.
            fix = least_squares(loss, [38.0, 0.0, 18.0, 0], args=(False,))
            free = least_squares(loss, [38.0, 0.0, 18.0, 0, 2.0], args=(True,))
            out[kind].update(
                delta_narrow=2 * (fix.cost - free.cost),
                sigma_A=abs(free.x[-1]),
                mu=free.x[-2] + center,
                scale=scale,
            )
    return out


def plate():
    with fits.open(P / "spField-103932-60615.fits") as h:
        table = h[5].data
        y = h[0].data
        iv = h[1].data
        mask = h[3].data
        w = 10 ** (h[0].header["COEFF0"] + np.arange(y.shape[1]) * h[0].header["COEFF1"])
        i = np.flatnonzero(table["SDSS_ID"] == 76299650).item()
        result = dict(
            n=len(y),
            fiber=int(table["CONFFIBERID"][i]),
            target=fixed_control((w, y[i], iv[i], mask[i])),
        )
        for key, keep in [
            ("sky", table["OBJTYPE"] == "SKY"),
            ("others", (table["OBJTYPE"] != "SKY") & (np.arange(len(y)) != i)),
        ]:
            ids = np.flatnonzero(keep)
            q = [fixed_control((w, y[k], iv[k], mask[k]), sky=key == "sky") for k in ids]
            pairs = [(n, r) for n, r in zip(ids, q) if r is not None]
            a = np.array([v for n, v in pairs])
            winner = pairs[np.argmax(a[:, 0])][0]
            result[key] = dict(
                total=len(ids),
                usable=len(a),
                z_quantiles=np.percentile(a[:, 0], [0, 5, 50, 95, 100]),
                rms=np.std(a[:, 0]),
                above=int(sum(a[:, 0] >= result["target"][0])),
                best_fiber=int(table["CONFFIBERID"][winner]),
                best_selection=str(table["CARTONNAME"][winner]),
                best_control=pairs[np.argmax(a[:, 0])][1],
            )
        return result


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
    from source import check_controls

    check_controls(s)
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


def ring(star):
    """Illustrative flat passive ring. Integrate blackbody annuli out to one solar radius."""
    from gas_sed import bands, ext

    _, temp, p, ebv = star["x"]
    r = star["Rsun"]
    x = np.geomspace(0.035, 1.0, 1400)
    law = temp * (2 / (3 * np.pi)) ** 0.25 * (r / x) ** 0.75
    b = bands(law, 1000 / p) * 10 ** (-0.4 * ext[-3:] * ebv)
    area = np.pi * np.diff(x * x) / np.pi
    pred = np.cumsum(((b[1:] + b[:-1]) * 0.5 * area[:, None])[::-1], axis=0)[::-1]
    out = []
    for deg in [0, 30, 60, 75]:
        field = pred * np.cos(np.deg2rad(deg))
        chi = (((field - star["excess"]) / star["error"]) ** 2).sum(axis=1)
        ix = np.flatnonzero(law[:-1] <= 1800.0)
        k = ix[chi[ix].argmin()]
        out.append(dict(inclination=deg, chi2=chi[k], rin=x[k], temperature=law[k], flux=field[k]))
    return out


def positions(s, uk):
    # Linearized blend model. A stationary sky position is common to K and SPHEREx.
    # Actual displacement measured from epoch-2016 Gaia, in arcsec in the tangent plane.
    r = s["centroid"]["red"]
    mu = pd.read_csv(P / "field.csv")
    m = mu[mu.source_id == 3297624010960666624].iloc[0]
    red = np.array([m.pmra, m.pmdec]) * ((r["mean_year"] - 2016.0) / 1000)
    ukpos = uk["propagated"]

    def run(floor):
        ukcov = uk["cov"] + np.eye(2) * floor[0] ** 2
        rcov = r["cov"] + np.diag(r["jack"] ** 2) + np.eye(2) * floor[1] ** 2
        # Conditional positions. Stationary object contributes 2/3 in K and 87% in red.
        W1 = np.linalg.inv(ukcov)
        W2 = np.linalg.inv(rcov)
        o1 = uk["offset"]
        o2 = r["offset"]
        a, b = 0.67, 0.87
        z = np.linalg.solve(
            a * a * W1 + b * b * W2, a * W1 @ (o1 + a * ukpos) + b * W2 @ (o2 + b * red)
        )
        du = o1 - a * (z - ukpos)
        dr = o2 - b * (z - red)
        attached = o1 @ W1 @ o1 + o2 @ W2 @ o2
        blend = du @ W1 @ du + dr @ W2 @ dr
        return dict(
            floors=floor,
            moving=attached,
            static_blend=blend,
            best_static=z,
            # Profile likelihood odds only. Give the blend its optimal location for free.
            weight=expit(0.5 * (blend - attached) + np.log([1.0, 1 / 99])),
        )

    return dict(reference=run([0.06, 0.12]), stress=run([0.15, 0.3]), propagated_red=red)


def independent(s, models):
    # Forecast SPHEREx from older data only. Do not refit the infrared spectrum.
    from gas_sed import blackbody, wd_spectrum

    result = []
    for b in models[:4]:
        g, t, p, e = b["x"]
        w = np.array([d["wl"] for d in s["bins"]])
        star = wd_spectrum(b["kind"], b["x"], w)
        color, rad = b["dust"]["best"]
        thermal = blackbody(color, rad, 1000 / p, w) * 10 ** (
            -0.4
            * e
            * np.interp(w, [0.8, 1.25, 1.65, 2.2, 3.35, 4.6], [1.86, 0.89, 0.56, 0.35, 0.19, 0.15])
        )
        measured = np.array([d["mean"] for d in s["bins"]])
        noise = np.array([d["noise"] for d in s["bins"]])
        change = np.array([d["scale"] for d in s["bins"]])
        covariance = np.diag(noise**2) + np.outer(change, change) + 0.07**2 * np.outer(star, star)

        def fit(wmin, wmax=np.inf):
            ok = (w > wmin) & (w < wmax)
            precision = np.linalg.inv(covariance[ok][:, ok])
            a = thermal[ok]
            y = (measured - star)[ok]
            width = 1 / np.sqrt(a @ precision @ a)
            amp = (a @ precision @ y) * width**2
            return dict(
                amp=amp,
                noise=width,
                chi_wd=y @ precision @ y,
                chi_pred=(y - a) @ precision @ (y - a),
                chi_fit=(y - amp * a) @ precision @ (y - amp * a),
                n=ok.sum(),
            )

        result.append(
            dict(
                star=star,
                warm=thermal,
                red=fit(2.45),
                three=fit(2.45, 3.82),
                all_channels=fit(0.0),
                cov=covariance,
            )
        )
    return result


def inspect_fiber():
    from source import PLATE

    with fits.open(PLATE) as h:
        from scipy.ndimage import gaussian_filter1d, median_filter
        from scipy.signal import find_peaks

        t = h[5].data
        w = 10 ** (h[0].header["COEFF0"] + np.arange(h[0].data.shape[1]) * h[0].header["COEFF1"])
        i = np.flatnonzero(t["CONFFIBERID"] == 102)[0]
        y = h[0].data[i].astype(float)
        iv = h[1].data[i].astype(float)
        z = gaussian_filter1d((y - median_filter(y, 79)) * np.sqrt(iv), 1.5)
        j = find_peaks(z, distance=5)[0]
        j = j[(w[j] > 4000) & (w[j] < 9500)]
        j = j[np.argsort(z[j])[-12:]]
        redshift = w[j[-1]] / 6564.61 - 1
        predicted = (1 + redshift) * np.array([4862.68, 4960.30, 5008.24, 6564.61])
        return dict(
            id=str(t["SDSS_ID"][i]),
            trial_z=redshift,
            Hb_OIII_Ha=predicted,
            peaks=np.stack([w[j], z[j]], 1),
        )


def pixel_audit(data):
    """Use the same four-window baseline as panel B. Do not fit Pa14 as Ca."""
    from gas_measure import measures

    r = gas_models.windows(data)
    i = np.argmin(abs(r["w"] - 8554.605))
    assert abs(r["w"][i] - 8554.605) < 0.01 and r["j"][i] == 1

    def run(drop):
        take = (r["j"] < 3) & ((np.arange(len(r["w"])) != i) if drop else True)
        q = {k: r[k][take] for k in ["v", "j", "y", "dl"]}
        q.update({k: r[k][take][:, take] for k in ["cov", "null_cov"]})
        q.update(scale=r["scale"], snr=r["snr"])
        b = ((q["v"] >= 240) & (q["v"] < 360)) / np.diag(q["cov"])
        b /= b.sum()
        return dict(
            measure=measures(q),
            velocity=b @ q["v"],
            flux=1 + b @ q["y"],
            error=np.sqrt(b @ q["cov"] @ b),
            n=int(sum(b > 0)),
        )

    return dict(
        w=r["w"][i],
        v=r["v"][i],
        ratio=1 + r["y"][i],
        null_z=r["y"][i] / np.sqrt(r["null_cov"][i, i]),
        full=run(False),
        dropped=run(True),
    )


def spectrum_identity(h):
    header = h[0].header
    row = h[2].data[0]
    assert int(row["SDSS_ID"]) == 76299650 and int(row["CATALOGID"]) == 63050395130112188
    assert int(row["MJD"]) == int(header["MJD"]) == 60615 and int(header["FIELDID"]) == 103932
    # Primary RA/DEC are the field centre. RACAT/DECCAT locate the source.
    cat = np.array([row["RACAT"], row["DECCAT"]])
    plug = np.array([header["PLUG_RA"], header["PLUG_DEC"]])
    assert np.linalg.norm((cat - gas_spx.POS) * gas_spx.ARC) < 0.05
    assert np.linalg.norm((plug - gas_spx.POS) * gas_spx.ARC) < 1.0
    return dict(
        sdss=str(row["SDSS_ID"]),
        catalog=str(row["CATALOGID"]),
        mjd=int(row["MJD"]),
        catalog_position=cat,
        plug=plug,
    )


def spike_check():
    from gas_measure import measures, region
    from scipy.special import logsumexp
    from scipy.stats import qmc

    with fits.open(P / BOSS.name) as h:
        spectra = [unpack(h[i]) for i in [1, 5, 6]]
    out = {}
    for key, data in zip(["coadd", "first", "second"], spectra):
        w, y, iv, mask = data
        take = (w > 8540) & (w < 8562)
        results = {}
        for label, width in [("one", 0.99), ("three", 3.0), ("edge", 6.9)]:
            # Widen the suspect region toward the adjacent masked gap in the second frame.
            bad = abs(w - 8554.605) < width if label != "edge" else (w > 8543) & (w < 8557.6)
            altered = (w, y, np.where(bad, 0, iv), mask)
            r = region(altered)
            results[label] = measures(r)
        out[key] = dict(
            panel_b=pixel_audit(data),
            w=w[take],
            flux=y[take],
            ivar=iv[take],
            mask=mask[take],
            deletions=results,
        )
    w, y, iv, m = spectra[0]
    use = (w > 8543) & (w < 8557.6)
    # Replace the suspect interval with exposure 1 on its local continuum scale.
    base = []
    for data in spectra[:2]:
        r = region(data)
        base.append(np.interp(w[use], r["w"], r["base"]))
    scale = base[0] / base[1]
    y2, iv2 = y.copy(), iv.copy()
    y2[use] = spectra[1][1][use] * scale
    iv2[use] = spectra[1][2][use] / scale**2
    out["first_only_patch"] = summary((w, y2, iv2, m))
    for key, seed in [("masked", 5917), ("repeat", 40681)]:
        r = gas_models.windows((w, y, np.where(use, 0, iv), m))
        model = {}
        for name in gas_models.MODELS + ["magnetic"]:
            power = 19 if name in ["pair", "triplet"] else 17
            draws = qmc.Sobol(7, scramble=True, seed=seed).random_base2(power)
            model[name] = gas_models.compare(r, 54, draws, name)
        logs = np.array([v["log_evidence"] for v in model.values()])
        odds = logs[0] - logsumexp(logs[1:]) + np.log(6) + np.log([1 / 6, 1 / 99])
        out[key] = dict(fits=model, ring_weights=expit(odds), seed=seed)
    return out


def detector():
    from source import F

    out = {}
    for name in ["spFrame-r1-00375520.fits.gz", "spFrame-r1-00375521.fits.gz"]:
        with fits.open(F / name) as h:
            t = h[5].data
            i = np.flatnonzero(t["SDSS_ID"] == 76299650).item()
            r = h[3].data[0]
            x = np.arange(h[0].data.shape[1])

            assert r["FUNC"].strip() == "legendre" and t["CONFFIBERID"][i] == 234
            w = 10 ** np.polynomial.legendre.legval(
                2 * (x - r["XMIN"]) / (r["XMAX"] - r["XMIN"]) - 1, r["COEFF"][i]
            )
            use = (w > 8540) & (w < 8562)
            # Extracted, sky-subtracted detector samples before coaddition.
            # Do not infer a cosmic ray from a single bad-pixel flag.
            out[name] = dict(
                index=x[use],
                w=w[use],
                trace=h[7].data[i, use],
                counts=h[0].data[i, use],
                ivar=h[1].data[i, use],
                mask=h[2].data[i, use],
                sky=h[6].data[i, use],
                adjacent_counts=h[0].data[[i - 1, i + 1]][:, use],
            )
    return out


def review(data, profiles, ztf, motion, rawmotion, a, s, uk):
    # These checks were defined only after inspecting the original target.
    g = gas_time.gaia_epoch(ztf["frequency_per_day"], ztf["semiamplitude"])
    files = ["gas_models.py", "gas_measure.py", "gas_lines.py", BOSS]
    mag = cached("magnetic", files, lambda: gas_models.stress(data, profiles))
    with fits.open(P / BOSS.name) as h:
        mag["subexposures"] = [gas_models.absorption_test(unpack(ext), False) for ext in h[5:]]
    ir = gas_sed.review(s, profiles["main"]["fits"]["annulus"], g["source"])
    checks = gas_spx.astrometry(a)
    return dict(
        after="51cdad3538331575ad5be3da7a742a81f27eab72",
        gaia4=g,
        xp=gas_time.earlier(summary(data)["total"]),
        erass=gas_time.xray(),
        magnetic=mag,
        methane=gas_sed.methane(a, ir[0]["solution"]),
        fiber102=inspect_fiber(),
        detector=detector(),
        spike=cached("spike", files + ["evidence.py", P / BOSS.name], spike_check),
        ir=ir,
        checks=checks,
        tracking=gas_motion.absolute(motion, uk, checks, ir[0]["solution"]),
        untime_history=gas_motion.wise_history(rawmotion),
        neowise=gas_motion.forced_epochs(),
    )


def build(full):
    raw = hashes()
    assert len(raw["spx"]) == 382 and len(raw["untimely"]) == 32
    with fits.open(BOSS) as h:
        identity = spectrum_identity(h)
        data = unpack(h[1])
        classification = h[2].data["SUBCLASS"][0].strip()
        exposure = h[0].header["EXPTIME"]
    with fits.open(P / BOSS.name) as h:
        assert spectrum_identity(h)["sdss"] == identity["sdss"]
        assert all(np.array_equal(x, y, equal_nan=True) for x, y in zip(data, unpack(h[1])))
        sub = [dict(sec=ext.header["EXPTIME"], measure=summary(unpack(ext))) for ext in h[5:]]
    assert len(sub) == 2
    profiles = cached(
        "gas",
        ["gas_models.py", "gas_measure.py", "gas_lines.py", BOSS],
        lambda: gas_models.linefits(data),
    )
    ztf = cached("period", ["gas_time.py", P / "ztf.csv"], gas_time.optical)
    # Conditional mass-transfer check only. Poisson thinning for 10-day rectangular
    # one-mag eruptions, with starts wholly inside this observed interval.
    ztf["outburst_scenarios"] = {}
    for cycle in [1.0, 10.0]:
        mu = (np.ptp(ztf["mjd"]) - 10) / 365.25 / cycle * ztf["hit_10d"]
        ztf["outburst_scenarios"][cycle] = dict(
            expected_seen=mu, zero=np.exp(-mu), quiet_weight=expit(mu + np.log([1.0, 1 / 99]))
        )
    gaia = pd.read_csv(P / "gdr3.csv")
    assert len(gaia) == 1 and gaia.source_id.iloc[0] == 3297624010960666624
    g = gaia.iloc[0]
    dist = 1000 / (g.parallax + np.array([1, 0, -1]) * g.parallax_error)
    rawmotion = gas_motion.raw()
    motion = gas_motion.register(rawmotion)
    uk = gas_motion.ukframe()
    a = gas_spx.rows()
    assert sorted(a.file) == sorted(raw["spx"])
    assert not a.duplicated(["mjd", "det"]).any()
    s = gas_spx.spectrum(a)
    s["images"] = [
        dict(
            file=r.file,
            mjd=r.mjd,
            det=r.det,
            status=r.status,
            **(
                dict(wl=r.wl, bw=r.bw, flux=r.flux, error=r.error, refs=r.nref, shift=r.shift)
                if r.status == "ok"
                else {}
            ),
        )
        for r in a.sort_values("file").itertuples()
    ]
    # Background sensitivity to neighbour positions and a second, wider PSF.
    s["field_offsets_arcsec"] = gas_spx.field()[0][:-8]
    ir = gas_sed.grid()
    registered = gas_spx.spectrum(a[(a.status == "ok") & (a.nref > 0)])
    for k in ir[:4]:
        k["ring"] = ring(k)
    mag, err = gas_sed.phot()
    prior = (P / "vizier.cfa.harvard.edu.tsv").read_text(encoding="utf-8")
    prior = prior.split("J_A_A_688_A168_table3:")[1].split("#Table")[0]
    prior = next(l for l in prior.splitlines() if "Color+Mag" in l and "063.360476" in l)
    assert len(pd.read_csv(P / "specall.csv", comment="#")) == 0
    out = dict(
        gaia=dict(
            id=str(gaia.source_id.iloc[0]),
            position=gas_spx.POS,
            pm=[g.pmra, g.pmdec],
            plx=g.parallax,
            error=g.parallax_error,
            pc=dist,
            ly=dist * 3.26156,
            MG=g.phot_g_mean_mag - 5 * np.log10(dist / 10),
            ruwe=g.ruwe,
            multi=g.ipd_frac_multi_peak,
            variable_flag=g.phot_variable_flag,
        ),
        prior_A168_table3=prior,
        optical=dict(
            identity=identity,
            sloan_class=classification,
            seconds=exposure,
            emission=summary(data),
            atmosphere_null=gas_sed.atmosphere_null(data),
            subexposures=sub,
            absorption=lines(data),
            plate=plate(),
            families=gas_models.MODELS,
            profiles=profiles,
            edge_on_mass054=parameters(profiles["main"]["fits"]["annulus"], 0.54),
        ),
        ztf=ztf,
        ukidss=uk,
        untimely={str(b): gas_motion.fit(motion, b) for b in (0, 1, 2)},
        photometry=dict(
            order="PS1 grizy Gaia G BP RP UKIDSS K AllWISE W1 W2",
            mag=mag,
            error=err,
            model_order="DB, DB fixed 12370, DA, DA fixed 19510. Repeat at 20 percent floor. x = logg Teff plx EBV. Dust p05/50/95.",
            solutions=ir,
            limits=gas_sed.tilt(
                ir[0], profiles["main"]["fits"]["annulus"], ir[0]["ring"][1]["rin"]
            ),
        ),
        spherex=s,
        forecast=independent(s, ir),
        require_bright_reference=dict(
            bins=registered["bins"],
            red=independent(registered, ir)[0]["red"],
            three=independent(registered, ir)[0]["three"],
            position=registered["centroid"]["red"],
        ),
        position_test=positions(s, uk),
        units="vacuum Angstrom, km/s, EW in Angstrom positive in named direction, normalized optical flux minus 1 for profiles, IR microJy, micrometres, arcsec east/north, proper motions mas/yr, parallax mas, time MJD, distances pc or ly, masses and radii solar, temperatures K",
        sha256=raw,
    )
    out["retrospective"] = review(data, profiles, ztf, motion, rawmotion, a, s, uk)
    if full:
        out["survey"] = survey()
        links = pd.read_csv(D / "same_field.csv")
        w = links[links.tag_star == "cb129aec29c42b8178"].drop_duplicates("tag")
        out["survey"]["same_plate"] = w[["tag", "score", "flag"]].to_dict("records")
    return compact(out)


def readable(x, level=0):
    """Keep each control fibre and each plotted bin on one reviewable line."""
    short = json.dumps(x, ensure_ascii=False, allow_nan=False)
    if isinstance(x, list) and all(isinstance(v, (float, int)) for v in x):
        return short  # one covariance row or numerical series per line
    if len(short) <= 350 or not isinstance(x, (dict, list)):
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
