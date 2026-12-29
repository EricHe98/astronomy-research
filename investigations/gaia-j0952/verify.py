"""Offline checks on reduced photometry. No network or archive code on the default path."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from statistics import NormalDist

import numpy as np
from scipy.special import ndtr

DAY = 86400.0
ORIGIN = 2459000.5
FROZEN = "e07a7c775055fc88c6dafe5e8511d0b65eee984e79cea23b9f3c6d2f8bad47e4"


def check(a, b, tol=1.0e-7):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol, equal_nan=False)


def column(rows, name):
    return np.array([r[name] for r in rows])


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
    from scipy.optimize import least_squares

    t, y, e = (af[key] for key in ("t", "loss", "err"))
    d, _ = phase(t, frozen["epoch"])
    half = frozen["epoch"][1] / 2
    sigma = frozen["gauss"][6]
    a = np.stack(
        [np.ones_like(d), profile(d, 4.42, sigma), profile(half - abs(d), 4.42, sigma)], axis=1
    )

    def fit(keep):
        def residual(b):
            u = ((y[keep] - a[keep] @ b) / e[keep]) / 2
            return np.sign(u) * np.sqrt(5 * np.log1p(u * u))

        result = least_squares(residual, [-0.007, 0.39, 0])
        assert result.success
        return result.x[-1] / (1 - result.x[0])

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


def la_silla(data, frozen):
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
    se = max(white, white * red, jack, records["floor"])
    check([b[2], se], [records["main"]["scale"], records["adopted_se"]])
    controls = column(records["control"], "z")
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


def calendar(data, frozen, timing):
    """Check all stored barycentric predictions. Site clocks need an ephemeris."""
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
        check(chirp, data["physical"]["derived"][str(m)]["chirp"], 1.0e-6)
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
    blob = Path("prediction.json").read_bytes()
    assert sha256(blob).hexdigest() == FROZEN
    frozen = json.loads(blob)
    data = json.loads(Path("evidence.json").read_bytes())
    if args.export:
        rows = gaia_rows(data)
        with args.export.open("xb") as f:
            np.savez_compressed(f, **rows)
        return
    with np.load("readings.npz", allow_pickle=False) as af:
        if args.archive:
            for k, v in gaia_rows(data).items():
                check(v, af[k], 1.0e-6 if k == "t" else 1.0e-10)
        gaia(data, frozen, af)
        between_dips(af, frozen)
    timing = centers(data, frozen)
    ground = la_silla(data, frozen)
    backcast(data, frozen, timing)
    decam(data, frozen)
    physical(data, frozen)
    calendar(data, frozen, timing)
    if args.figure:
        if args.figure.exists():
            parser.error("Choose a new file for the diagnostic figure.")
        draw(args.figure, timing, ground)
    print("PASS • reduced observations and assigned cycles. No blind search or pixel extraction.")


if __name__ == "__main__":
    main()
