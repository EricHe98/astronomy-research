"""Offline checks on reduced photometry. No network or archive code on the default path."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from statistics import NormalDist

import numpy as np
import math

HERE = Path(__file__).resolve().parent
ARRAYS = "21c5a5b8c876655de89b57fc338c5128e49608029948fba6edd60ccc588892ab"


DAY = 86400.0
ORIGIN = 2459000.5
FROZEN = "e07a7c775055fc88c6dafe5e8511d0b65eee984e79cea23b9f3c6d2f8bad47e4"


def check(a, b, tol=1.0e-7):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol, equal_nan=False)


def column(rows, name):
    return np.array([r[name] for r in rows])


def ndtr(x):
    # Scalar libm is sufficient for these short, exposure-integrated profiles.
    x = np.asarray(x)
    return np.fromiter(
        (0.5 * math.erfc(-u / math.sqrt(2)) for u in x.flat), float, count=x.size
    ).reshape(x.shape)


def digest(rows):
    """Authenticate names, dtypes, shape and values independently of ZIP metadata."""
    h = sha256()
    for k in sorted(rows):
        a = np.asarray(rows[k])
        assert a.dtype.kind in "biuf" and np.isfinite(a).all()
        a = np.ascontiguousarray(a, dtype=a.dtype.newbyteorder("<"))
        h.update(json.dumps([k, a.dtype.str, a.shape], separators=(",", ":")).encode() + b"\0")
        h.update(a.tobytes())
    return h.hexdigest()


def timing_grid(data, frozen, af):
    """Repeat the 14 visit-local fits without using cycle assignments to locate dips."""
    ep, p, _ = frozen["epoch"]
    a = frozen["gauss"]
    times = []
    for row in data["centres"]:
        sel = af["visit"] == row["visit"]
        t, y, e = (af[name][sel] for name in ("t", "loss", "err"))
        trial = np.arange(-55, 55.01, 0.1) + np.median(t)
        model = a[5] + a[3] * profile(t[None, :] - trial[:, None], 4.42, a[6])
        cost = np.sum(5 * np.log1p(((model - np.clip(y, -0.4, 1.1)) / (2 * e)) ** 2), axis=1)
        i = cost.argmin()
        assert 0 < i < len(trial) - 1
        w = np.exp((cost[i] - cost) / 2)
        lo, hi = np.interp([0.16, 0.84], w.cumsum() / w.sum(), trial)
        k = phase(t.mean(), frozen["epoch"])[1]
        assert k == row["k"]
        check(
            np.array([trial[i], lo, hi]) - (ep + k * p), [row["oc"], row["lo"], row["hi"]], 0.00001
        )
        times.append(trial[i])
    ref = data["rats"]["checks"]["grid"]
    for tol, values in ref["gaia"].items():
        test = steady_grid(times, float(tol))
        assert test["n"] == values["n"] == 1289953 and test["ends"] == values["ends"]
        check(test["feasible"], values["feasible"], 1e-7)
        assert bool(test["feasible"]) == (float(tol) > 15)
    frames = sorted(data["rats"]["photometry"]["sky_primary"]["table"], key=lambda x: x["relative"])
    faint = [r["t"] for r in frames if r["keep"] and r["relative"] < 0.90]
    for name, selection in (("joint", faint), ("joint_two", faint[:2])):
        trial = steady_grid(np.r_[times, selection], 25.0)
        assert trial["ends"] == ref[name]["ends"] and trial["n"] == ref[name]["n"]
        check(trial["feasible"], ref[name]["feasible"], 1e-7)
    toy = steady_grid(np.arange(15) * 381.859 + np.sin(np.arange(15)), 2)
    assert [a[0] for a in toy["feasible"]] == [14, 28, 42]
    print(
        "Re-fitted 14 Gaia centers • checked all endpoint counts",
        test["n"],
        "including alternate cycle assignments",
    )


def control_floor(af, records, A, block):
    """Independently fit every comparison light curve with the same deletion rule."""
    refs = records["control"]
    check(af["control_id"], column(refs, "id").astype(np.int64), 0)
    flux = af["control_flux"]
    err = af["control_error"]
    assert flux.shape == err.shape == (193, 80) and np.all(err > 0)

    def solve(mask):
        x = A[mask] / err[:, mask, None]
        cov = np.linalg.inv(x.transpose(0, 2, 1) @ x)
        rhs = np.einsum("ijk,ij->ik", x, flux[:, mask] / err[:, mask])
        return np.einsum("ijk,ik->ij", cov, rhs), np.sqrt(cov[:, -1, -1])

    pars, white = solve(block >= 0)
    scale = pars[:, -1]
    rescale = np.linalg.norm((flux - pars @ A.T) / err, axis=1) / np.sqrt(A.shape[0] - A.shape[1])
    leave = np.stack([solve(block != j)[0][:, -1] for j in np.unique(block)], axis=1)
    jack = np.std(leave, axis=1) * np.sqrt(leave.shape[1] - 1)
    se = np.maximum.reduce([white, white * rescale, jack])
    floor = max(scale.std(ddof=1), 1.4826 * np.median(abs(scale - np.median(scale))))
    check(floor, records["floor"])
    z = scale / np.maximum(se, floor)
    for name, actual in [
        ("scale", scale),
        ("white", white),
        ("rescale", rescale),
        ("leave", leave),
        ("jack", jack),
        ("se", se),
        ("z", z),
    ]:
        check(actual, column(refs, name), 1e-6)
    print("La Silla • 193 comparison stars × 80 frames, empirical floor", round(floor, 4))
    return z, floor


def weighted_signal(y, e, p, bands, groups, ref):
    """Eliminate one nuisance level per band, then delete whole observing groups."""

    def solve(mask):
        w = e[mask] ** -2
        labels = np.unique(bands[mask], return_inverse=True)[1]

        def center(a):
            means = np.bincount(labels, w * a[mask]) / np.bincount(labels, w)
            return a[mask] - means[labels]

        x, r = center(p), center(y)
        xx = (w * x) @ x
        xy = (w * x) @ r
        return xy / xx, 2 * xy - xx, xx

    b, gain, power = solve(np.ones(len(y), bool))
    deleted = [solve(groups != g)[0] for g in np.unique(groups)]
    jack = np.std(deleted) * np.sqrt(len(deleted) - 1)
    assert len(y) == ref["n"] and len(deleted) == ref["groups"]
    check(
        [b, gain, np.sqrt(power), jack],
        [ref[k] for k in ("beta", "gain", "power", "jack")],
        0.00002,
    )
    return b, gain, jack


def color_test(data, frozen, af):
    t, dt, y, e, block = (af["color_" + k] for k in ("t", "dt", "loss", "error", "campaign"))
    a = frozen["gauss"]
    d, _ = phase(t, frozen["epoch"])
    p = a[3] / (1 - a[5]) * profile(d, dt, a[6], forecast_error(t, frozen))
    result = weighted_signal(
        y, e, p, af["blue"], block, next(r for r in data["checks"] if r["test"] == "colors")
    )
    check(result, [-4.2812142, -36.96436, 4.7133734], 0.00002)
    print(
        "Gaia combined BP/RP • failed color check, amplitude, gain, jackknife", np.round(result, 3)
    )


def image_test(data, frozen):
    """Repeat the four reduced-image fits and the new-frame gain with flat filter levels."""
    scores = data["image_scores"]
    for tag in ("instcal_seeing", "instcal_fixed", "raw_seeing", "raw_fixed"):
        subset = [
            r for r in scores["target"] if r["source"] + "_" + r["ap"] == tag and r["nref"] >= 10
        ]
        rows = sorted(subset, key=lambda x: x["id"])
        t, dt, y, e, g, b, old, ids = (
            column(rows, k)
            for k in ("t", "dt", "flux", "error", "campaign", "band", "catalog", "id")
        )
        assert len(np.unique(ids)) == 31 and old.sum() == 23 and (e > 0).all()
        a = frozen["gauss"]
        d, _ = phase(t, frozen["epoch"])
        pred = a[3] / (1 - a[5]) * profile(d, dt, a[6], forecast_error(t, frozen))
        check(pred, column(rows, "pred"), 1e-7)
        base = np.empty_like(y)

        # Integrate the same unknown constant per filter in both hypotheses.
        def score(mask, q):
            value = 0.0
            for label in np.unique(b):
                j = mask & (b == label)
                z = (1 - q[j]) / e[j]
                xy = z @ (y[j] / e[j])
                xx = z @ z
                value += xy**2 / xx - np.log(xx)
            return value

        for label in np.unique(b):
            j = old & (b == label)
            z = (1 - pred[j]) / e[j]
            base[b == label] = (z @ (y[j] / e[j])) / (z @ z)
        result = weighted_signal(1 - y / base, e / base, pred, b, g, scores[tag]["all"])
        for field, keep in [("transfer", np.ones(len(t), bool)), ("omit_2023", ids != 1194211)]:

            def addition(q):
                return score(keep, q) - score(old, q)

            gain = addition(pred) - addition(np.zeros_like(y))
            check(gain, scores[tag][field]["frozen_gain"], 0.00002)
        if tag == "instcal_seeing":
            j = np.flatnonzero(ids == 1194211).item()
            use = (b == b[j]) & old
            weight = e[use] ** -2
            level = weight @ y[use] / weight.sum()
            err = np.sqrt(e[j] ** 2 + 1 / weight.sum())
            check(
                [level, err, (y[j] - level) / err],
                [
                    scores[tag]["transfer"]["constant"]["1194211"][k]
                    for k in ("mean", "sigma", "residual_sigma")
                ],
            )
            blue = scores["r_color"]["1477041"]
            assert blue["blue"] == 3
            ceiling = np.sqrt(2 * np.pi) * a[3] * a[6] / ((1 - a[5]) * dt[j])
            check(
                [dt[j], y[j] / level, ceiling, blue["blue_median"] * (1 - ceiling)],
                [90, 0.8813, 0.0794, 0.8803],
                0.0006,
            )
            print(
                "DECam • 31-frame scale, gain, jackknife",
                np.round(result, 3),
                "extra-frame gain with / without April 2023",
                np.round([scores[tag]["transfer"]["frozen_gain"], gain], 3),
            )


def site_and_rival(data, af, epoch, k, t, joint, cycles, y, w):
    """Check CTIO dates and the particular light-time counterexample, not an outer-orbit search."""
    from datetime import datetime

    for key, times, rows, col in [
        ("frozen_delay", t, data["timetable"], "ctio_utc"),
        ("joint_delay", joint, data["observer_update"]["events"], "joint_ctio_utc"),
    ]:
        seconds = np.array(
            [(datetime.fromisoformat(r[col]) - datetime(2020, 5, 31)).total_seconds() for r in rows]
        )
        check(times - af[key], seconds, 0.001)
    ep, p, _ = epoch
    triples = data["triple"]
    (b,) = [
        r
        for raw in triples["rows"]
        if (r := dict(zip(triples["fields"], raw)))
        and [r[s] for s in ("grid", "clock_s", "step", "mult", "selection", "mass")]
        == [3500, 5, 1, 1, "joint", 1]
    ]
    star = next(
        r
        for r in data["light"]["solutions"]
        if r["mult"] == 1
        and r["av"] == 0.25
        and r["skymapper"]
        and not r["drift"]
        and r["atmospheres"] == ["DA", "DA"]
    )
    # One fewer intervening dip. Refit the intercept and slope, holding the
    # selected third body's period and quadratures at the archived solution.
    cycles = cycles.copy()
    y = y.copy()
    cycles[0] += 1
    y[0] -= p

    def basis(x):
        return np.column_stack([np.ones(len(x)), x / (365.25 * DAY)])

    def curve(x):
        u = 2 * np.pi * x / (b["yr"] * 365.25 * DAY)
        return (
            0.5 * star["dp"] / p * x * x
            + b["cos_s"] * (1 - np.cos(u))
            + b["sin_s"] * (np.sin(u) - u)
        )

    x = cycles * p
    fit = np.linalg.lstsq(basis(x) * w[:, None], (y - curve(x)) * w, rcond=None)[0]

    def arrival(j):
        x = j * p
        return ep + x + curve(x) + basis(x) @ fit

    nearby = k - np.rint((arrival(k) - t) / p).astype(int)
    check(nearby, column(rows, "triple_k"), 0)
    check(arrival(nearby) - t, column(rows, "triple_offset_s"), 0.001)
    print(
        "44 pairs of CTIO UTC centers • alternative triple offsets (s)",
        np.round((arrival(nearby) - t)[::11], 1),
    )


def supplement(data):
    """Optional archive path. Re-reduce the comparison field using the original PSF apertures."""
    from validate import reserve, wfi_controls
    from decam import wfi_geometry, wfi_field, wfi_times, wfi_calibrate, wfi_measure, wfi_master
    from rivals import ctio_clock

    q = reserve()
    cols = q[q.band != "sm"]
    result = {
        "color_" + key: cols[key].to_numpy() for key in ("t", "dt", "loss", "error", "campaign")
    }
    result["blue"] = cols.band.eq("bp").to_numpy()
    stars, xy, meta = wfi_geometry(wfi_field())
    meta = wfi_times(meta)
    measured = wfi_measure(stars, xy, meta, wfi_master()["sky"], True)
    a, m, f, e = wfi_calibrate(stars, meta, measured, "primary")
    ctrl, floor = wfi_controls(a, m, f, e)
    ref = data["rats"]["photometry"]["sky_primary"]
    check(ctrl.scale.to_numpy(), column(ref["control"], "scale"), 1e-6)
    check(floor, ref["floor"])
    idx = a.index.get_indexer(ctrl.id)
    assert (idx >= 0).all() and m.keep.all()
    result["control_id"] = ctrl.id.to_numpy(dtype="int64")
    result["control_flux"] = f[:, idx].T / a.med.to_numpy()[idx, None]
    result["control_error"] = e[:, idx].T / a.med.to_numpy()[idx, None]
    # Save only the Earth/site delay. UTC reconstruction applies it to
    # independently fitted epochs on the offline path.
    convert = ctio_clock()[1]
    for name, events, key in [
        ("frozen", data["timetable"], "bjd_tdb"),
        ("joint", data["observer_update"]["events"], "joint_bjd_tdb"),
    ]:
        times = (column(events, key) - ORIGIN) * DAY
        utc = convert(times)
        result[name + "_delay"] = times - (utc.mjd - 59000.0) * DAY
    return result


def steady_grid(times, error=10.0, pmin=120.0, pmax=10800.0):
    """All linear ephemerides within error seconds of every supplied center."""
    t = np.sort(np.asarray(times))
    t = t - t[0]
    span = t[-1]
    assert 4 * error < pmin and np.all(np.diff(t) > 2 * error)
    # Each interior point of a clock deviates from the interpolation
    # through the first/last measurements by at most twice the tolerance.
    # At most one integer can do this per endpoint count for this span.
    n = np.arange(
        int(np.ceil((span - 2 * error) / pmax)), int(np.floor((span + 2 * error) / pmin)) + 1
    )
    first, last = int(n[0]), int(n[-1])
    assert span / last > 4 * error
    for center in t[1:-1]:
        pos = n * (center / span)
        n = n[np.abs(pos - np.rint(pos)) * span <= (2 * error + 1e-6) * n]
        if not len(n):
            break
    candidates = []
    for count in n:
        m = np.rint(count * t / span)
        # A common intercept exists iff all intercept intervals overlap
        # pairwise. Intersect the resulting bounds on the period.
        i, j = np.triu_indices(len(t), 1)
        dm = m[j] - m[i]
        if np.any(dm <= 0):
            continue
        diff = t[j] - t[i]
        low = max(pmin, np.max((diff - 2 * error) / dm))
        high = min(pmax, np.min((diff + 2 * error) / dm))
        if low <= high + 1e-10:
            candidates.append([int(count), float(low), float(high)])
    return dict(ends=[first, last], n=last - first + 1, feasible=candidates)


def gaia_rows(data):
    from archive import series, target
    from search import phot

    raw = target()
    canonical = raw.sort_values("transit_id").to_csv(index=False, lineterminator="\n").encode()
    assert sha256(canonical).hexdigest() == data["inputs"]["EPOCH_PHOTOMETRY_CCD"]["sha256"]
    a = series(raw)
    t, clipped, err = phot(a)
    ok = np.isfinite(t + clipped + err)
    loss = 1 - a[1] / np.nanmedian(np.where(ok, a[1], np.nan), axis=0)
    np.testing.assert_allclose(clipped[ok], np.clip(loss[ok], -0.4, 1.1), atol=1e-12)
    visit, af = np.nonzero(ok)
    return {
        "t": t[ok],
        "loss": loss[ok],
        "err": err[ok],
        "visit": visit.astype("uint8"),
        "af": (af + 1).astype("uint8"),
    }


def phase(t, epoch):
    """Invert the same radiation-law expansion as the discovery, in TDB seconds."""
    t0, p, dp = epoch
    x = (t - t0) / p
    cycles = x - dp * x**2 / 2 + 11 * dp**2 * x**3 / 18
    k = np.rint(cycles)
    return (cycles - k) * p / (1 - dp * x), k.astype(int)


def forecast_error(t, frozen):
    t0, p, _ = frozen["epoch"]
    k = (t - t0) / p
    x = np.column_stack((np.ones_like(k), k * 1.0e-5, 0.5 * p * k**2 * 1.0e-12))
    var = np.max([np.sum((x @ cov) * x, axis=1) for cov in frozen["covariances"]], axis=0)
    offset = np.max(abs(x @ np.asarray(frozen["shape"]).T), axis=1)
    return np.sqrt(var + offset**2)


def profile(offset, duration, width, blur=0.0):
    """Unit-depth Gaussian averaged over the shutter. Timing blur preserves area."""
    s = np.hypot(width, blur)
    return (
        np.sqrt(2 * np.pi)
        * width
        / duration
        * (ndtr((offset + duration / 2) / s) - ndtr((offset - duration / 2) / s))
    )


def gaia(data, frozen, af):
    t, y, e, g = (af[k] for k in ("t", "loss", "err", "visit"))
    assert len(t) == 1082 and len(np.unique(g)) == 128
    assert np.all(e > 0) and np.all(np.isfinite(t + y + e))
    assert len(np.unique(np.stack([g, af["af"]]), axis=1).T) == len(t)
    clip = np.clip(y, -0.4, 1.1)
    d, _ = phase(t, frozen["epoch"])
    inner = abs(d) < 10
    assert (sum(inner), len(np.unique(g[inner]))) == (62, 18)
    assert set(column(data["centres"], "visit")) <= set(g[inner])
    print(
        "Gaia readings, changed by clipping, visits, central ±10 s, central visits:",
        len(t),
        sum(clip != y),
        len(np.unique(g)),
        sum(inner),
        len(np.unique(g[inner])),
    )
    assert np.count_nonzero(clip != y) == 6
    scores = {}
    for r in data["ensembles"]:
        if r["shape"] != "gauss":
            continue
        epoch = r["par"][:3]
        even, odd, zero, width = r["par"][3:]
        offset, k = phase(t, epoch)
        model = zero + np.where(k % 2, odd, even) * profile(offset, 4.42, width)
        costs = [np.sum(5 * np.log1p(((obs - model) / e) ** 2 / 4)) for obs in (clip, y)]
        check(costs[0], r["cost"], 0.0001)
        check(
            costs[1],
            {"clock": 968.931, "other": 1138.486, "local": 1231.964, "steady": 1211.447}[r["name"]],
            0.001,
        )
        scores[r["name"]] = costs
        print(r["name"], "Gaia costs clipped / raw", np.round(costs, 3))
    for i in (0, 1):
        assert sorted(scores, key=lambda name: scores[name][i]) == [
            "clock",
            "other",
            "steady",
            "local",
        ]


def between_dips(af, frozen):
    """Test a secondary halfway between deep events, same shape, fixed clock."""

    t, y, e = (af[key] for key in ("t", "loss", "err"))
    d, _ = phase(t, frozen["epoch"])
    half = frozen["epoch"][1] / 2
    sigma = frozen["gauss"][6]
    a = np.stack(
        [np.ones_like(d), profile(d, 4.42, sigma), profile(half - abs(d), 4.42, sigma)], axis=1
    )

    def fit(keep):
        # The score is 5 log(1 + u²), u = residual/(2σ).
        # Each reweighted normal equation is its first-order condition.
        mat, s, values = a[keep], e[keep], y[keep]
        b = np.array([-0.007, 0.39, 0])
        for _ in range(100):
            u = (values - mat @ b) / (2 * s)
            w = 1 / (s * np.sqrt(1 + u * u))
            new = np.linalg.lstsq(mat * w[:, None], values * w, rcond=None)[0]
            if max(abs(new - b)) < 1e-12:
                return new[-1] / (1 - new[0])
            b = new
        raise ArithmeticError("Interleaved dip fit failed to converge")

    # Fixed half-years from the reference epoch. Also shift the cut by a quarter-year.
    result = fit(np.ones_like(t, bool))
    errors = []
    for offset in (0, 0.5):
        block = np.floor((t - frozen["epoch"][0]) / (DAY * 365.25 / 2) + offset)
        leave = [fit(block != i) for i in np.unique(block)]
        errors.append(np.std(leave) * np.sqrt(len(leave) - 1))
    print(
        "Interleaved dip • depth and half-year deletion errors (%)",
        np.round(np.array([result, *errors]) * 100, 3),
    )
    check([result, *errors], np.array([1.717, 1.330, 1.878]) / 100, 1.0e-5)


def centers(data, frozen):
    rows = data["centres"]
    E, P, _ = frozen["epoch"]
    k = column(rows, "k")
    y = column(rows, "oc")
    sigma = np.hypot(1.0, (column(rows, "hi") - column(rows, "lo")) / 2)
    t = E + k * P + y
    check(ORIGIN + t / DAY, data["figure"]["timing"]["bjd_tdb"], 1.0e-8)
    order = np.argsort(t)
    t, k, y, sigma = (a[order] for a in (t, k, y, sigma))
    group = np.cumsum(np.r_[True, np.diff(t) > DAY])
    assert len(t) == 14 and group[-1] == 13

    def solve(keep, degree):
        X = np.vander(k / 1.0e5, degree + 1, increasing=True)
        b = np.linalg.lstsq(X[keep] / sigma[keep, None], y[keep] / sigma[keep], rcond=None)[0]
        rms = np.sqrt(np.average((y - X @ b)[keep] ** 2, weights=sigma[keep] ** -2))
        return b, rms

    line, r1 = solve(group > 0, 1)
    curve, r2 = solve(group > 0, 2)
    scale = 2 / (P * 1.0e10)
    deleted = np.array([solve(group != j, 2)[0][2] * scale for j in np.unique(group)])
    ref = data["diagnostics"]["center_check"]
    check([r1, r2], [ref["constant"]["rms"], ref["quadratic"]["rms"]], 1.0e-5)
    check(deleted, ref["omit_dp"], 1.0e-17)
    check(curve[2] * scale, ref["quadratic"]["dp"], 1.0e-17)
    print(
        "14 centers at assigned cycles • RMS steady / curved (s)",
        np.round([r1, r2], 3),
        "derivative and deletion range in 1e-12",
        np.round(1.0e12 * np.array([curve[2] * scale, deleted.min(), deleted.max()]), 3),
    )
    return k, y, sigma, line, curve


def la_silla(data, frozen, af):
    """Compute the target prediction from timestamps before using any measured flux."""
    records = data["rats"]["photometry"]["sky_primary"]
    rows = records["table"]
    t, dt = (column(rows, k) for k in ("t", "dt"))
    assert len(rows) == 80 and column(rows, "keep").all() and np.all(np.diff(t) > 0)
    assert np.all(dt > 0)
    d, k = phase(t, frozen["epoch"])
    check(d, column(rows, "phase"), 1.0e-5)
    check(k, column(rows, "cycle"))
    a = frozen["gauss"]
    depth = a[3] / (1 - a[5])
    pred = depth * profile(d, dt, a[6], forecast_error(t, frozen))
    check(pred, column(rows, "pred"), 1.0e-7)
    selected = pred > 0.08
    check(selected, column(data["figure"]["rats"], "highlight"))
    y, e = (column(rows, s) for s in ("relative", "err"))
    assert np.all(np.isfinite(y + e)) and np.all(e > 0)
    assert sum(selected) == 10 and selected[np.argsort(y)[:8]].all()
    check(100 * y, column(data["figure"]["rats"], "light_pct"))
    # Normalize out a slope but keep the clock and pulse shape fixed.
    A = np.column_stack([np.ones(len(t)), (t - t.mean()) / 3600, -pred])
    block = np.floor((t - t[0]) / 960)

    def solve(keep):
        return np.linalg.lstsq(A[keep] / e[keep, None], y[keep] / e[keep], rcond=None)[0]

    b = solve(block >= 0)
    leave = [solve(block != i)[2] for i in np.unique(block)]
    jack = np.std(leave) * np.sqrt(len(leave) - 1)
    check(leave, records["main"]["leave"])
    white = np.sqrt(np.linalg.inv((A.T / e**2) @ A)[2, 2])
    red = np.linalg.norm((y - A @ b) / e) / np.sqrt(len(t) - 3)
    controls, floor = control_floor(af, records, A, block)
    se = max(white, white * red, jack, floor)
    check([b[2], se], [records["main"]["scale"], records["adopted_se"]])
    assert len(controls) == 193 and np.all(controls < b[2] / se)
    print(
        "La Silla • ten forecast frame IDs",
        column(rows, "i")[selected],
        "include the eight dimmest. Scale ± SE",
        np.round([b[2], se], 3),
    )
    print("Range after omitting each 16-minute block", np.round([min(leave), max(leave)], 3))
    # Exploratory 6.36-minute orbit: allow a second loss halfway between dips.
    # Keep phase blurring in the first fit. The second conditions on the WFI lag.
    half = frozen["epoch"][1] / 2
    for lag, blur in [(0, forecast_error(t, frozen)), (records["phase_fit"]["lag"], 0.0)]:
        off = (d - lag + half) % (2 * half) - half
        basis = np.column_stack(
            [A[:, :2], -profile(off, dt, a[6], blur), -profile(half - abs(off), dt, a[6], blur)]
        )
        x = basis / e[:, None]
        coef = np.linalg.lstsq(x, y / e, rcond=None)[0]
        variance = np.sum(((y - basis @ coef) / e) ** 2) / (len(y) - 4)
        nominal = np.sqrt(np.linalg.inv(x.T @ x)[-1, -1] * max(variance, 1))
        leave = [
            np.linalg.lstsq(x[block != i], (y / e)[block != i], rcond=None)[0][-1]
            for i in np.unique(block)
        ]
        error = max(nominal, np.std(leave) * np.sqrt(len(leave) - 1))
        check([coef[-1], error], [0.05470, 0.05446] if lag == 0 else [0.00418, 0.02295], 0.00002)
        print(
            "La Silla interleaved loss, SE in % of baseline, lag (s)",
            np.round([100 * coef[-1], 100 * error, lag], 3),
        )
    return y, e, selected, A @ b


def calendar(data, frozen, timing, af):
    """Verify both forecasts and convert each to CTIO using the bundled site delays."""
    rows = data["timetable"]
    update = data["observer_update"]["events"]
    t = (column(rows, "bjd_tdb") - ORIGIN) * DAY
    k = column(rows, "k")
    residual, tick = phase(t, frozen["epoch"])
    assert len(t) == 44 and np.all(np.diff(k.reshape(4, 11), axis=1) == 1)
    check(residual, 0, 0.0001)
    check(tick, k)
    check(column(update, "k"), k)
    err = forecast_error(t, frozen)
    check(err, column(rows, "frozen_sigma_s"), 0.00051)
    z = NormalDist().inv_cdf(0.975)
    check(z * column(rows, "frozen_sigma_s"), column(update, "frozen_95_half_s"), 0.00051)
    event = data["rats"]["checks"]["fit"]
    j, y, s = timing[:3]
    X = np.vander(np.r_[event["k"], j] / 1.0e5, 3, increasing=True)
    Y = np.r_[event["oc"], y]
    A = np.vander(k / 1.0e5, 3, increasing=True)
    E, P, _ = frozen["epoch"]
    for clock in (1, 5, 15):
        sigma = np.r_[np.hypot(clock, 2.0), s]
        mat = X / sigma[:, None]
        q = np.linalg.lstsq(mat, Y / sigma, rcond=None)[0]
        var = max(1, np.sum(((Y - X @ q) / sigma) ** 2) / (len(Y) - 3))
        cov = np.linalg.inv(mat.T @ mat) * var
        sig = np.sqrt(np.sum((A @ cov) * A, axis=1))
        key = "joint_sigma_s" if clock == 5 else f"joint_sigma_clock{clock}_s"
        check(sig, column(update, key), 0.0006)
        if clock == 5:
            joint = E + k * P + A @ q
            check(joint - t, column(update, "joint_offset_s"), 0.0006)
            check(ORIGIN + joint / DAY, column(update, "joint_bjd_tdb"), 2.0e-9)
            check(sig * z, column(update, "joint_95_half_s"), 0.0006)
            site_and_rival(
                data, af, frozen["epoch"], k, t, joint, np.r_[event["k"], j], Y, 1 / sigma
            )
    intervals = np.array([column(update, s)[::11] for s in ("frozen_95_half_s", "joint_95_half_s")])
    check(np.ceil(intervals), [[81, 82, 84, 101], [25, 26, 26, 31]])
    print("44 BJD TDB predictions • first half-width per date, frozen then joint (s)")
    print(np.ceil(intervals).astype(int))


def decam(data, frozen):
    """Invert the asymmetric chart bars, refit filter baselines on every deletion."""
    rows = data["figure"]["decam"]
    pct = column(rows, "observed_pct")
    loss = -np.log1p(-pct / 100)
    err = np.log1p(column(rows, "minus_pct") / (100 - pct))
    check(err, -np.log1p(-column(rows, "plus_pct") / (100 - pct)))
    t = (column(rows, "bjd_tdb") - ORIGIN) * DAY
    a = frozen["gauss"]
    d, _ = phase(t, frozen["epoch"])
    h = profile(d, column(rows, "dt"), a[6], forecast_error(t, frozen))
    pred = -np.log1p(-h * a[3] / (1 - a[5]))
    bands = column(rows, "filter")
    nights = column(rows, "campaign")

    def fit(use):
        w = err[use] ** -2
        ids = np.unique(bands[use], return_inverse=True)[1]

        def center(x):
            mu = np.bincount(ids, x[use] * w) / np.bincount(ids, w)
            return x[use] - mu[ids]

        x, y = center(pred), center(loss)
        power = (x * w) @ x
        xy = (x * w) @ y
        if power < 1.0e-10:
            return np.nan, power, np.nan, np.nan
        beta = xy / power
        var = np.sum(w * (y - beta * x) ** 2) / (len(x) - len(np.unique(ids)) - 1)
        return beta, power, np.sqrt(max(1, var) / power), 2 * xy - power

    for name, use in [("aper2", nights > 0), ("omit58259", nights != 58259)]:
        b, p, se, gain = fit(use)
        blocks = np.unique(nights[use])
        leave = [fit(use & (nights != n)) for n in blocks]
        valid = [v[0] for v in leave if v[1] >= 0.01 * p]
        jack = np.std(valid) * np.sqrt(len(valid) - 1) if len(valid) > 1 else np.nan
        ref = next(r for r in data["checks"] if r["test"] == name)
        check([b, se, gain], [ref["beta"], ref["nominal"], ref["gain"]], 0.0002)
        assert len(valid) == len(blocks)
        check(jack, ref["jack"], 0.0001)
        print(
            "DECam",
            sum(use),
            "exposures • scale, nominal, block error, gain",
            np.round([b, se, jack, gain], 3),
            "deletions retaining ≥1% information",
            len(valid),
            "/",
            len(blocks),
        )


def physical(data, frozen):
    """Circular, point-mass, GR-only interpretation, conditional on dip count."""
    _, p, dp = frozen["epoch"]
    solar_time = 1.3271244e20 / 299792458.0**3
    for m in (1, 2):
        chirp = (m * p) / (2 * np.pi * solar_time) * (-5 * m * dp / (192 * np.pi)) ** 0.6
        gm, rsun, c, pc = 1.3271244e20, 695700000.0, 299792458.0, 3.085677581491367e16
        period = m * p
        mass = chirp * 2**0.2
        a = (gm * 2 * mass * (period / (2 * np.pi)) ** 2) ** (1 / 3)
        radius = 0.0112 * rsun * np.sqrt((1.44 / mass) ** (2 / 3) - (mass / 1.44) ** (2 / 3))
        year = DAY * 365.25
        strain = (
            4
            * (gm * chirp) ** (5 / 3)
            * (2 * np.pi / period) ** (2 / 3)
            / (c**4 * (1000 / 1.301927) * pc)
        )
        predicted = dict(
            p=period,
            dp=dp * m,
            msyr=dp * m * year * 1000,
            sd_msyr=0.37e-12 * m * year * 1000,
            f_mHz=2000 / period,
            chirp=chirp,
            sd_chirp=0.6 * 0.37e-12 / abs(dp) * chirp,
            equal_mass=mass,
            sep_km=a / 1000,
            speed_kms=2 * np.pi * a / period / 1000,
            equal_cold_radius_km=radius / 1000,
            equal_central_duration=period / np.pi * np.arcsin(2 * radius / a),
            h0=strain,
            point_yr=3 * p / (8 * abs(dp) * year),
        )
        derived = data["physical"]["derived"][str(m)]
        assert set(derived) == set(predicted)
        for key, value in predicted.items():
            check(derived[key] / value, 1, 1e-7)
        print(m, "dips per orbit • conditional chirp mass (solar)", round(chirp, 3))


def backcast(data, frozen, timing):
    """Predict the single 2010 epoch using just the 14 assigned Gaia centers."""
    k, y, err, _, _ = timing
    r = data["rats"]["checks"]["fit"]
    p = frozen["epoch"][1]
    groups = np.cumsum(np.r_[True, np.diff(k * p + y) > DAY])

    def predict(use, degree):
        X = np.vander(k[use] / 1.0e5, degree + 1) / err[use, None]
        x = np.vander([r["k"] / 1.0e5], degree + 1)[0]
        b = np.linalg.lstsq(X, y[use] / err[use], rcond=None)[0]
        return x @ b, np.sqrt(x @ np.linalg.inv(X.T @ X) @ x)

    for deg in [1, 2]:
        central, formal = predict(groups > 0, deg)
        delete = np.array([predict(groups != g, deg)[0] for g in np.unique(groups)])
        omitted = np.std(delete) * np.sqrt(len(delete) - 1)
        delta = central - r["oc"]
        if deg == 1:
            check(
                [delta, delta - np.rint(delta / p) * p, formal, omitted],
                [418.84, 36.98, 2.26, 54.84],
                0.006,
            )
        if deg == 2:
            check([central, formal, omitted, delta], [-455.933, 10.305, 6.741, 5.033], 0.001)
        print(
            "2010 fit minus observation, nearest-cycle residual, formal and deletion scales (s)",
            "linear" if deg == 1 else "quadratic",
            np.round([delta, delta - np.rint(delta / p) * p, formal, omitted], 2),
        )


def draw(path, timing, ground):
    """A portable diagnostic, independent of the image-cache report graphics."""
    import matplotlib.pyplot as plt

    k, y, s, line, curve = timing
    light, e, chosen, model = ground
    fig, (a, b) = plt.subplots(2, 1, figsize=(10, 6), layout="constrained")
    ink, teal, red = "#15334b", "#007970", "#b64318"
    x = np.linspace(k.min(), k.max(), 300) / 1.0e5
    a.set_title("Gaia   /   A steady clock misses the ends of the sequence", loc="left", color=ink)
    a.errorbar(k / 1.0e5, y, yerr=s, fmt="o", ms=5, capsize=2, color=ink, label="14 dip centers")
    for q, color, name in [(line, red, "Steady"), (curve, teal, "Changing")]:
        a.plot(x, np.polynomial.polynomial.polyval(x, q), color=color, label=name)
    a.legend(frameon=False, loc="lower center", ncol=3)
    a.set(
        xlabel="Assigned dip number relative to 2017 (hundreds of thousands)",
        ylabel="Arrival minus reference (s)",
    )
    frame = np.arange(1, len(light) + 1)
    b.set_title(
        "La Silla   /   All eight faintest images fall in the ten forecast windows",
        loc="left",
        color=ink,
    )
    for i in frame[chosen]:
        b.axvspan(i - 0.5, i + 0.5, color="#bceae1", zorder=-2)
    b.errorbar(
        frame, light * 100, yerr=e * 100, fmt=".", capsize=1, color=ink, label="2010 measurements"
    )
    b.plot(
        frame,
        model * 100,
        linestyle="none",
        marker="_",
        color=red,
        markersize=7,
        label="Gaia times, fitted depth and baseline",
    )
    b.legend(frameon=False, ncol=2, loc="lower right", fontsize=9)
    b.set(ylabel="Relative light (%)", xlabel="Exposure number in a single night", xlim=(0, 81))
    b.set_ylim(bottom=100 * np.min(light - e) - 9)
    for ax in (a, b):
        ax.grid(axis="y", color="#e3edf1", linewidth=0.7)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=140)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", type=Path, help="write a separate two-panel replay chart")
    parser.add_argument(
        "--archive", action="store_true", help="compare with Gaia using the archive client"
    )
    parser.add_argument(
        "--export", type=Path, help="write the Gaia reduction from archive inputs and exit"
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("The replay requires Python assertions.")
    blob = (HERE / "prediction.json").read_bytes()
    assert sha256(blob).hexdigest() == FROZEN
    frozen = json.loads(blob)
    data = json.loads((HERE / "evidence.json").read_bytes())
    if args.archive or args.export:
        rows = {**gaia_rows(data), **supplement(data)}
    if args.export:
        with args.export.open("xb") as f:
            np.savez_compressed(f, **rows)
        return
    with np.load(HERE / "readings.npz", allow_pickle=False) as source:
        af = dict(source)
        assert digest(af) == ARRAYS, "Reduced array digest mismatch"
        if args.archive:
            assert rows.keys() == af.keys()
            for k, v in rows.items():
                check(
                    v,
                    af[k],
                    0.001
                    if k.endswith("_delay")
                    else 1e-6
                    if k.endswith("_t") or k == "t"
                    else 1e-9,
                )
        timing_grid(data, frozen, af)
        color_test(data, frozen, af)
        gaia(data, frozen, af)
        between_dips(af, frozen)
    timing = centers(data, frozen)
    ground = la_silla(data, frozen, af)
    backcast(data, frozen, timing)
    decam(data, frozen)
    physical(data, frozen)
    image_test(data, frozen)
    calendar(data, frozen, timing, af)
    if args.figure:
        if args.figure.exists():
            parser.error("Choose a new file for the diagnostic figure.")
        draw(args.figure, timing, ground)
    print("PASS • reduced observations and assigned cycles. No blind search or pixel extraction.")


if __name__ == "__main__":
    main()
