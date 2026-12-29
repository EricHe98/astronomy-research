"""Physical checks and retrospective tests. The two locked forecasts stay immutable."""

import astropy.units as u
import numpy as np
from astropy.constants import GM_sun, R_sun, c
from forecast import kernel, published, score, season
from moments import C, measure
from period import nights, predictions, scan, series, summarize


def split(d):
    return series(published(), d[d.group == "bridge"]), d[d.group != "bridge"]


def holdout(d):
    z = d.group == "reserve"
    b = d[z]
    result = {}
    for k, mix in predictions(d[~z], b.mjd.to_numpy()).items():
        s = summarize(mix)
        diff = b.value.to_numpy() - s["mean"]
        V = s["cov"] + kernel(b.mjd, b.sigma)
        result[k] = dict(
            score=score(mix, b),
            distance=diff @ np.linalg.solve(V, diff),
            sigma=np.sqrt(np.diag(V)),
            mean=s["mean"],
        )
    return result


def shape(early, late, h=1, scale=1):
    both = series(early, late)

    def run(data, reset=False):
        return scan(data, h, 35 * scale, 30 * scale, reset)

    e, m, one, reset = run(early), run(late), run(both), run(both, True)
    return dict(old=e, modern=m, rigid=one, reset=reset, gain=reset["chi"] - e["chi"] - m["chi"])


def sensitivity(rows):
    d = nights(rows)
    e, m = split(d)
    joint = series(e, m)
    by_year = {}
    for year in sorted(set(season(joint.mjd))):
        v = shape(e[season(e.mjd) != year], m[season(m.mjd) != year])
        by_year[str(year)] = [v["old"]["p"], v["modern"]["p"], v["gain"]]
    by_method = {}
    for k in ("line1", "line2", "line3", "700", "1000", "linear", "cubic", "strict", "v", "wing"):
        alt = nights(rows, k, ["new", "reserve"])
        # These scans compare periods only. The wing contrast is dimensionless,
        # so normalize by its range. Do not interpret these costs as chi squares.
        if k == "wing":
            alt.value *= 400
        f = scan(alt)
        by_method[k] = [len(alt), f["p"]]
    results = {}
    for h in (1, 2):
        for label, early, scale in [
            ("base", e, 1),
            ("double", e, 2),
            ("no2011", e.iloc[1:], 1),
            ("no2020", published(), 1),
            ("neither", published().iloc[1:], 1),
        ]:
            q = shape(early, m, h, scale)
            results[f"{h}-{label}"] = [q["old"]["p"], q["modern"]["p"], q["gain"]]
    return dict(omitted_year=by_year, method=by_method, common_price=results)


def robust(spectra):
    # The same continuum as the velocity measurements. Exclude ALL
    # flagged line pixels, omit the core, pair both wings at each radius.
    report = {}
    for h, ar in spectra:
        if h["group"] not in ("new", "reserve"):
            continue
        w, y, ok, err, ca, _, _, _ = measure(ar, h["bc"], profile=True)
        q = ar[3, (ar[0] >= 8380) & (ar[0] <= 8780)]
        z = C * (w[None, :] / ca[:, None] - 1)
        centers = np.arange(90, 511, 60)
        diff = []
        for v in z:
            med = []
            for j in (-1, 1):
                med.append(
                    [
                        np.median(y[t])
                        if (t := ok & (q == 0) & (abs(v - j * s) < 30)).sum() >= 2
                        else np.nan
                        for s in centers
                    ]
                )
            diff.append(np.subtract(med[1], med[0]))
        diff = np.array(diff)
        report[h["file"]] = dict(
            pairs=np.isfinite(diff).sum(axis=1),
            contrast=np.nanmean(diff, axis=1),
            observatory_v=measure(ar, 0)["median_v"],
            stacks={str(step): stack(h, ar, step)[3] for step in (30, 45, 60, 90)},
        )
    return report


def future(d, t):
    # Two phenomenological descriptions, not predictions of an unobserved
    # orbital velocity. Total scales include 32 km/s measurement error.
    from period import forecast

    m = split(d)[1]
    results = {}
    for name, annual in [("recent", False), ("annual", True)]:
        s = summarize(forecast(m, t, annual))
        results[name] = dict(
            velocity=s["mean"], error=np.sqrt(s["scale"] ** 2 + 32**2 + 35**2 + 30**2)
        )
    return dict(mjd=t, **results)


def physics(p, e=0.35):
    gm = 0.673 * GM_sun
    a = (3 * gm**1.5 * (p * u.d).to(u.s) / (2 * np.pi * c**2 * (1 - e**2))) ** 0.4
    return dict(
        radius_Rsun=(a / R_sun).value, orbital_min=(2 * np.pi * (a**3 / gm) ** 0.5).to_value(u.min)
    )


def study(rows, spectra, nods):
    d = nights(rows)
    e, m = split(d)
    nominal = shape(e, m)
    # 2026 dates are archive metadata only, rounded to whole MJD.
    wing = robust(spectra)
    # Include mask dependence in a fresh error envelope. The two locks keep
    # their original weights. This must not be used to revise their scores.
    alt = []
    for x in rows:
        if x["file"] in wing:
            s = wing[x["file"]]["stacks"]
            floor = max(abs(t["v"] - x["median_v"]) for t in s.values())
            alt.append(dict(x, stack=s["45"]["v"], sigma=max(x["sigma"], np.hypot(floor, 10))))
    alt_d = nights(alt, "stack")
    unc = nights(alt, "median_v")
    mask_check = {}
    for label, z in [("unflagged", alt_d), ("envelope", unc)]:
        sub = shape(e, z)
        mask_check[label] = dict(
            period=sub["modern"]["p"], gain=sub["gain"], endpoint_sigma=z.sigma.to_list()[-4:]
        )
    # Retrospective stress including raw nod disagreement. Preserve one
    # error floor per night irrespective of the number of apertures.
    for x in alt:
        offsets = []
        for nod in nods:
            if nod["product"] != x["file"]:
                continue
            for values in nod["velocities"].values():
                if None not in values:
                    offsets.append(abs(np.mean(values) - x["median_v"]))
        if offsets:
            x["sigma"] = max(x["sigma"], np.hypot(max(offsets), 10.0))
    raw = nights(alt)
    from period import retrospective
    mask_check["trend"] = retrospective(d, raw.sigma.to_numpy())
    mask_check["enlarged"] = raw.sigma.tolist()
    common_floor = raw.copy()
    common_floor["sigma"] = np.maximum(95.0, raw.sigma)
    mask_check["symmetric"] = holdout(series(d[d.group == "bridge"],common_floor))
    mask_check["symmetric_gain"] = shape(e,common_floor)["gain"]
    test = shape(e, raw)
    mask_check["nod_floor"] = dict(
        period=test["modern"]["p"],
        gain=test["gain"],
        endpoint_sigma=raw.sigma.to_list()[-4:],
        forecasts=holdout(series(d[d.group == "bridge"], raw)),
    )
    skip = shape(e, raw[abs(raw.mjd - 60815) > 1])
    mask_check["omit_may20"] = dict(period=skip["modern"]["p"], gain=skip["gain"])
    return dict(
        mask_check=mask_check,
        reserve=holdout(d),
        fundamental=nominal,
        harmonic=shape(e, m, 2),
        sensitivity=sensitivity(rows),
        wings=wing,
        scales={k: physics(nominal[k]["p"]) for k in ("old", "modern")},
        followup=future(d, np.array([61116.0, 61138.0, 61153.0, 61200.0, 61234.0])),
    )


def stack(h, ar, step=45):
    # Retrospective mask stress test. Pool ONLY pristine line samples from the
    # three transitions per resolution element. No absolute line ratios assumed.
    w, y, ok, err, ca, mask, _, _ = measure(ar, h["bc"], profile=True)
    q = ar[3, (ar[0] >= 8380) & (ar[0] <= 8780)]
    z = C * (w[None, :] / ca[:, None] - 1)
    grid = np.arange(-int(740 / step), int(740 / step) + 1) * step
    good = ok & (q == 0)
    med = []
    scatter = []
    for t in grid:
        use = (abs(z - t) < step / 2) & good
        # Display uncertainty includes inter-line differences.
        vals = [np.median(y[m]) for m in use if m.sum() >= 2]
        med.append(np.mean(vals) if vals else np.nan)
        scatter.append(np.std(vals, ddof=1) / np.sqrt(len(vals)) if len(vals) > 1 else np.nan)
    med = np.array(med)
    good = np.isfinite(med)
    cs = np.cumsum(np.interp(grid, grid[good], med[good]))
    idx = np.flatnonzero(cs >= cs[-1] * 0.5)[0]
    v = grid[idx] + step * ((cs[-1] * 0.5 - cs[idx - 1]) / (cs[idx] - cs[idx - 1]) - 0.5)
    return grid, med, np.array(scatter), dict(v=v, missing=int((~good).sum()), nbin=len(grid))
