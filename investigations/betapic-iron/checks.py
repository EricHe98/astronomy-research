"""Independent instruments, continuum choices, and column-density sensitivity."""

import numpy as np

import measure as m


def status(d):
    # ESO 68.C-0548(A): OB names explicitly OFF, plus 24 Sep OFF in
    # Brandeker et al. (2004), Table 1 despite an ON label in the product.
    off = (d["instrument_name"] == "UVES") & (
        (
            (np.isin(d["night"], [52279, 52289, 52313, 52314, 52315, 52540]))
            & (d["t_exptime"] > 1200)
        )
        | (d["night"] == 52306)
    )
    uncertain = (d["instrument_name"] == "UVES") & (d["night"] == 52538)
    return np.select([off, uncertain], ["offset", "sep22"], default="direct")


def response(d):
    # Resolution-dependent matched area for the lower-resolution instruments.
    y = d["flux"].astype(float)
    a = np.empty(y.shape[:2])
    for r in np.unique(d["res"]):
        i = d["res"] == r
        a[i] = m.matched(y[i], np.hypot(m.C / (2.355 * r), 0.75))
    return a


def independent(d, verbose=True):
    out = {}
    for inst in ("UVES", "FEROS"):
        sub = m.pick(d, d["instrument_name"] == inst)
        tag = status(sub)
        y = sub["flux"].astype(float)
        z = np.c_[
            m.measure(y)[:, :2],
            m.measure(y, width=7, side=(10, 24))[:, 0],
            response(sub)[:, :2],
        ]
        if verbose:
            print(inst, "flags", np.unique(tag, return_counts=True))
            for k in ("offset", "sep22"):
                if np.any(tag == k):
                    print(k, "individual 3859 areas", z[tag == k, 0].round(2))
        ok = tag == "direct"
        sd = m.pick(sub, ok)
        n, s, a, yr, g = m.collect(sd, z[ok])
        out[inst] = (n, s, a, yr, g)
        for j, t in enumerate(yr):
            mask = s == t
            e = m.se(a[mask]) if mask.sum() > 1 else np.full(g.shape[1], np.nan)
            if verbose:
                print(
                    inst,
                    t,
                    mask.sum(),
                    g[j].round(3),
                    e.round(3),
                    "night median",
                    np.median(a[mask], axis=0).round(3),
                )
        if inst == "UVES" and verbose:
            for use in (tag != "offset", np.ones(len(y), bool)):
                p = m.collect(m.pick(sub, use), z[use])[-1]
                print(
                    "Early comparison including", len(p), "seasons", p[:2, 0].round(3)
                )
    return out


def columns(d):
    """Invert two ground lines jointly, screen model. Include a spread in b."""
    from scipy.optimize import least_squares
    from scipy.special import ndtr

    y = d["flux"].astype(float)
    z = m.measure(y)[:, :2]
    obs, se = m.blocks(d, z)
    # The offset windows estimate scatter including imperfect stellar normalization.
    controls = np.array([m.eras(d, m.measure(y[:, :2], at=t)) for t in m.OFFSETS])
    se = np.maximum(se, np.std(controls, axis=0, ddof=1))
    u = np.arange(-8, 8.001, 0.025)

    def area(n, b, R):
        tau = 1.497e-3 * n * m.F[:2] * m.LINES[:2] / b
        sigma = np.hypot(m.C / (2.355 * R), 0.30)
        kernel = ndtr((5 - u) / sigma) - ndtr((-5 - u) / sigma)
        return (
            np.trapezoid(-np.expm1(-tau[:, None] * np.exp(-((u / b) ** 2))) * kernel, u)
            * m.LINES[:2]
            * (1e3 / m.C)
        )

    def fit(o, e, b=0.80, R=115000):
        s = least_squares(
            lambda n: (area(n[0], b, R) - o) / e, [2.0], bounds=(0.001, 15)
        )
        return s.x[0], float(1 / np.linalg.norm(s.jac)), 2 * s.cost

    result = []
    for v, e in zip(obs, se):
        central = fit(v, e)
        limits = np.array(
            [fit(v, e, b, r)[0] for b in (0.4, 0.95) for r in (95000, 125000)]
        )
        result.append([*central, limits.min(), limits.max()])
    print("COG error floors", se.round(3))
    print("COG N, local err, cost, b+resolution envelope", np.round(result, 3))
    return np.array(result), screen(obs, se, area)


def screen(obs, se, area):
    """Predict 3824 from 3859 alone under three one-layer explanations."""
    # Retrospective rivals use only the strong transition as input; the
    # weak ground line is a check within the same spectra, not another epoch.
    from scipy.optimize import brentq

    thermal = np.sqrt(2 * 1.380649e-23 * 1300 / (55.845 * 1.66053906660e-27)) / 1000

    def rival(y0, y1, b, res):
        def column(target):
            return brentq(lambda n: area(n, b, res)[0] - target, .01, 20.)

        n0, n1 = column(y0), column(y1)
        narrow = brentq(lambda v: area(n0, v, res)[0] - y1, .025, b)
        temp = 1300 * (narrow/thermal)**2
        cover = y1/y0
        # For fixed covering the width-only model needs an extreme thermal drop.
        return np.array([n0, n1, narrow, temp, cover, area(n0, thermal, res)[0],
                         area(n1, b, res)[1], cover*area(n0, b, res)[1],
                         area(n0, narrow, res)[1]])

    val = rival(obs[0, 0], obs[-1, 0], .80, 115000)
    grid = np.array([rival(obs[0, 0]+i*se[0, 0], obs[-1, 0]+j*se[-1, 0], b, res)
                     for b in (.4, .8, .95) for res in (95000, 115000, 125000)
                     for i in (-1, 0, 1) for j in (-1, 0, 1)])
    summary = np.array([val, grid.min(axis=0), grid.max(axis=0)])
    print("Reference, minimum and maximum over one-error corners, width and R")
    print("N0 N1 b Tmax covering warm-floor weak-column weak-area weak-width", summary)
    return summary


def rival(d):
    y = d["flux"].astype(float)
    cases = {}
    for name, z in [
        ("fixed", m.measure(y)),
        ("4", m.measure(y, width=4)),
        ("7", m.measure(y, width=7)),
        ("quartic", m.measure(y, side=(8, 34), order=4)),
        ("narrow", m.measure(y, side=(6, 15))),
        ("wide", m.measure(y, side=(8, 24))),
        ("matched", m.matched(y)),
    ]:
        g = m.eras(d, z)
        a, b, _, c = g[:, 0]
        cases[name] = [a, b, c, c - b, (c - b) / (a - b)]
    print("HARPS primary early, low, end, end–low, R")
    for k, v in cases.items():
        print(k, np.round(v, 3))
    return cases


def calcium(d):
    """Relative core flux and red-wing activity, not optical depths in a saturated line."""
    y = d["flux"].astype(float)
    c = y[:, 6:]
    # Anchor on the less active blue wing. Median per night so dense runs contribute once.
    scaled = c / np.median(c[:, :, m.V <= -55], axis=-1, keepdims=True)
    n, s, a, _, _ = m.collect(d, scaled)
    ref = np.percentile(a, 95, axis=0)

    def wing(lo, hi):
        use = (m.V >= lo) & (m.V <= hi)
        return np.mean(1 - scaled[:, :, use] / ref[:, use], axis=(1, 2))

    core = scaled[:, :, abs(m.V) <= 2].mean(axis=2)
    z = np.c_[core, wing(5, 25), wing(50, 85)]
    vals, errs = m.blocks(d, z)
    print(
        "K & H core/blue, relative doublet absorption at +5–25 and +50–85",
        vals.round(3),
        errs.round(3),
    )
    _, _, aux, _, _ = m.collect(d, z)
    ew = m.measure(y)
    # Independent stress tests for both types of comet wings, cut at upper quartile.
    for j in (2, 3):
        take = aux[:, j] <= np.quantile(aux[:, j], 0.75)
        select = np.isin(d["night"], n[take])
        t = m.pick(d, select)
        print(
            "Quiet wing",
            j,
            "nights",
            np.sum(take),
            np.unique(s[take & (s >= 2023)], return_counts=True),
            "primary",
            m.eras(t, ew[select])[:, 0].round(3),
        )
    return aux


def footprint(d):
    y = d["flux"].astype(float)
    ew = m.measure(y)
    n, s, a, yr, _g = m.collect(d, ew)
    n2, _, b, _, _ = m.collect(d, m.matched(y))
    assert np.array_equal(n, n2)
    print(
        "Late nights: night, season, products, BERV, area/weak, matched/weak/excited/CaI"
    )
    for i in np.where(s >= 2023)[0]:
        ok = d["night"] == n[i]
        print(
            n[i],
            s[i],
            ok.sum(),
            d["berv"][ok].mean().round(3),
            a[i, :2].round(3),
            b[i, :2].round(3),
            b[i, 2:5].sum().round(3),
            b[i, 5].round(3),
        )

    def contrasts(v, z):
        a, b, _, c = [z[mask].mean(axis=0) for mask in m.cohorts(v)]
        return (c - b), (c - b) / (a - b)

    for key in (n, yr):
        q = []
        for t in key:
            keep = n != t if key is n else s != t
            q.append(contrasts(np.unique(s[keep]), m.group(s[keep], a[keep, 0])))
        print(
            "Drop one",
            len(q),
            "Δ, R spans",
            np.array([np.min(q, 0), np.max(q, 0)]).round(3),
        )
    for tag, mask in [
        ("post fiber", d["season"] >= 2015),
        ("BERV <0", d["berv"] < 0),
        ("BERV >=0", d["berv"] >= 0),
    ]:
        print(
            tag,
            "seasons",
            np.unique(d["season"][mask]),
            m.eras(m.pick(d, mask), ew[mask])[:, :2].round(3),
        )
    return n, s, a, b


def common(d):
    night = np.intersect1d(
        d["night"][d["stage"] == "bridge"], d["night"][d["instrument_name"] == "UVES"]
    )
    print("Overlapping nights", night)
    result = []
    for tag, mask in [
        ("preselected", d["stage"] == "bridge"),
        ("reserve", d["stage"] == "pair"),
        ("UVES", d["instrument_name"] == "UVES"),
    ]:
        a = m.pick(d, mask & np.isin(d["night"], night))
        y = a["flux"].astype(float)
        z = np.c_[
            m.measure(y)[:, 0],
            m.measure(y, width=7, side=(10, 24))[:, 0],
            response(a)[:, 0],
        ]
        b = m.collect(a, z)[2]
        print(tag, "fixed, wide, matched", b.round(3), "mean", b.mean(axis=0).round(3))
        result.append(b)
    for b in result[:2]:
        delta = b - result[-1]
        print(
            "H minus U mean and SD",
            delta.mean(axis=0).round(3),
            delta.std(axis=0, ddof=1).round(3),
        )
    return np.stack(result)


def sensitivity(d):
    """Blocked contrasts. Apply null scatter as a floor rather than counting offsets as trials."""
    y = d["flux"].astype(float)
    z = m.measure(y)
    val, err = m.blocks(d, z)
    ctrl = np.stack([m.eras(d, m.measure(y, at=t)) for t in m.OFFSETS])
    # Offset-window scatter at the level of each era, and night scatter
    # on the six reserve HARPS minus UVES pairs, rounded up to 0.74 mA.
    err = np.maximum(err, ctrl.std(axis=0, ddof=1))
    _, s, _, yr, _ = m.collect(d, z)
    counts = np.array([(s == k).sum() for k in yr])
    for j, k in enumerate(m.cohorts(yr)):
        err[j, 0] = max(err[j, 0], 0.74 * np.sqrt((1 / counts[k]).sum()) / k.sum())
    print("Adopted era SE", err[:, :2].round(4))
    coef = np.array([[1.0, 0, 0, -1], [0.5, 0.5, 0, -1], [0, 1, 0, -1]])
    dif = coef @ val
    errors = np.sqrt((coef**2) @ (err**2))
    null = coef @ ctrl
    floor = null.std(axis=0, ddof=1)
    errors = np.maximum(errors, floor)
    print("Early, midpoint and low minus endpoint, plus controls")
    print(
        dif[:, :2].round(3),
        errors[:, :2].round(3),
        floor[:, :2].round(3),
        np.max(abs(null), axis=0)[:, :2].round(3),
    )
    a, b, _, c = val[:, 0]
    r = (c - b) / (a - b)
    jac = np.array([-r, r - 1, 0, 1]) / (a - b)
    print("R and propagated error", r, np.linalg.norm(jac * err[:, 0]))
    return dif, errors, floor


def april(d):
    """Retrospective removal of the complete Vrignaud & Lecavelier des Etangs night."""
    mask = d["night"] == 60794
    assert mask.sum() == 27 and (d["stage"][mask] == "late").all()
    np.testing.assert_allclose(d["t_exptime"][mask], 300, atol=0.01)
    areas = m.measure(d["flux"].astype(float))
    night = np.median(areas[mask, :2], axis=0)
    other = m.pick(d, ~mask)
    endpoint = m.eras(other, areas[~mask])[-1, :2]
    print("April 29 Fe I and six-night endpoint (mA)", night, endpoint)
    diff, err, _ = sensitivity(other)
    return [*night, *endpoint, diff[1, 0], err[1, 0]]


def recent(d):
    """Post-inspection calendar-year split, exact conditional rank only."""
    from itertools import combinations

    a = m.pick(d, d["stage"] == "late")
    y = a["flux"].astype(float)
    n, _s, v, _, _ = m.collect(a, np.c_[m.measure(y)[:, :2], m.matched(y)[:, :2]])
    t = np.array([float(r["t_min"]) for r in m.rows() if r["stage"] == "late"])
    year = m.group(a["night"], t) >= 60676  # 1 Jan 2025
    print(
        "Calendar years, fixed and matched",
        v[~year].mean(0).round(3),
        v[year].mean(0).round(3),
    )

    for fn, param in [(m.measure, "at"), (m.matched, "center")]:
        q = np.stack(
            [m.group(a["night"], fn(y, **{param: u}), np.median) for u in m.OFFSETS]
        )
        print(
            "Largest calendar contrast off line",
            np.max(abs(q[:, year].mean(1) - q[:, ~year].mean(1)), axis=0)[:2],
        )

    def delta(k):
        return v[k].mean(axis=0) - v[~k].mean(axis=0)

    all_splits = np.stack([delta(np.isin(n, c)) for c in combinations(n, year.sum())])
    print(
        "Rank of contrast",
        delta(year).round(3),
        (all_splits >= delta(year)).sum(axis=0),
        len(all_splits),
    )
    for width in (4, 5, 7):
        x = m.collect(a, m.measure(y, width=width))[2][:, 0]
        print("Width, change", width, x[year].mean() - x[~year].mean())
    return delta(year)


def width_check(d):
    # The post-fibre line spread function is narrower. Equalize empirically over a
    # larger range than the observed width difference. Compare to no convolution.
    from scipy.ndimage import gaussian_filter1d

    y = d["flux"].astype(float)
    p = m.eras(d, y)
    print(
        "Mean profile, depth, centroid relative to 20.2 and width",
        np.array([m.profile(x[0]) for x in p]).round(3),
    )
    # Equal Gaussian areas on a flat continuum, same grid and continuum fits as the data.
    # Isolate sensitivity to observed width, without assigning the change to the fibre.
    widths = np.array([1.32, 1.19])[:, None, None]
    lines = 1 - (0.2 / widths) * np.exp(-0.5 * (m.V / widths) ** 2)
    direct = m.measure(lines)[:, 0]
    ratio = m.matched(lines)[:, 0] / direct
    print("Equal-area widths, direct mA and matched/direct", direct, ratio)
    assert np.ptp(direct) < 0.002
    np.testing.assert_allclose(ratio, [1.0153, 1.0819], atol=0.0001)
    for sig in (0.0, 0.55, 0.85):
        mask = d["pipeline"] == "HARPS_3.8"
        trial = y.copy()
        if sig:
            trial[mask] = gaussian_filter1d(y[mask], sig, axis=-1)
        print(
            "Extra broadening, EW by era",
            sig,
            m.eras(d, m.measure(trial))[:, 0].round(3),
        )
    # Confirm that weighting by products does not set the direction.
    for label, z in [
        ("all products", m.measure(y)),
        ("all nights", m.collect(d, m.measure(y))[2]),
    ]:
        s = d["season"] if label == "all products" else m.collect(d, y)[1]
        print(label, np.array([z[mask, 0].mean() for mask in m.cohorts(s)]).round(3))
