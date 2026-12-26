"""Retrospective alias comparison on one shared grid, including the weak nights."""

import json

import numpy as np
from archive65 import PER, Z
from motion import TAIL_SIGMA, absorb, sample, smooth_log
from scipy.ndimage import gaussian_filter1d, map_coordinates
from scipy.special import expit, log_ndtr, logsumexp, ndtr

# Include the prior, maximum speed, nightly shift and exposure scatter.
VMAX = 1800.0


def logmean(x, axis=None):
    return logsumexp(x, axis=axis) - np.log(x.size if axis is None else x.shape[axis])


def percent(x, h):
    p = np.exp(h - logsumexp(h))
    return np.interp([0.025, 0.16, 0.5, 0.84, 0.975], np.cumsum(p) - p / 2, x).tolist()


def library(rows, line, noise, sky, jitter, dv=5.0, dh=12.0, ramp_max=216):
    # Tabulate a Gaussian averaged over a linear velocity ramp. Use the exact
    # sinusoidal mean and endpoint difference of each exposure at evaluation.
    vgrid = np.arange(-VMAX, VMAX + 0.01, dv)
    ramps = np.arange(0, ramp_max + 0.01, dh)
    cubes = []
    widths = [65.0, 90.0, 125.0, 165.0]
    for r in rows:
        v, f, w = r["lines"][line]
        ok = abs(v) < 1500
        v, f, w = v[ok], f[ok], np.sqrt(w[ok]) / noise
        x = np.vander(v / 1500, 3)
        if sky:
            x = np.column_stack([x, np.interp(v, *r["sky"])])
        q = np.linalg.qr(x * w[:, None])[0]
        y = f * w
        y -= q @ (q.T @ y)
        z = v[None, :] - vgrid[:, None]
        data = []
        for h in ramps:
            ll = []
            for sigma in widths:
                if h > 0:
                    g = (
                        (ndtr((z + h) / sigma) - ndtr((z - h) / sigma))
                        * np.sqrt(2 * np.pi)
                        * sigma
                        / (2 * h)
                    )
                else:
                    g = np.exp(-0.5 * (z / sigma) ** 2)
                g = g * w
                g -= (g @ q) @ q.T
                n = np.sum(g**2, axis=1)
                t = g @ y / np.sqrt(n + 15.0**-2)
                a = 0.5 * t**2 + log_ndtr(t) + np.log(2) - 0.5 * np.log1p(n * 15**2)
                ll.append(smooth_log(a, jitter / dv) if jitter else a)
            data.append(ll)
        cubes.append(np.array(data).transpose(1, 0, 2))
    return cubes, dv, dh, jitter


def wing_curve(rows, angles, fold, wing, cut):
    # Predict disjoint Balmer wings rather than multiply their scores into Ha.
    keep = np.array([r["keep"] for r in rows])
    day = np.array([r["day"] for r in rows])[keep]
    data = [p for p, use in zip(wing[str(cut)]["points"], keep) if use]
    y = np.array([p["v"] for p in data])
    e = np.array([p["e"] for p in data])
    ss = np.array([r["s"] for r in rows])[keep] / (60 * PER * fold)
    W = np.linalg.inv(np.diag(e**2 + 35**2) + 25**2 * (day[:, None] == day))
    # The common mean is integrated with the same flat prior under each orbit.
    W -= np.outer(W.sum(0), W.sum(1)) / W.sum()
    X = -np.sin(angles[:, keep]) * np.sinc(ss)
    K = np.arange(2.5, 350, 5)
    h = (X @ W @ y)[:, None] * K - 0.5 * ((X @ W) * X).sum(1)[:, None] * K**2
    return logmean(h, 1)


def score(rows, lib, fold, wing, step=10.0, nphase=96, night=25.0, detail=True, limit=200.0):
    cubes, dv, dh, _ = lib
    days = np.array([r["day"] for r in rows])
    labels = np.unique(days)
    line_for_predictions = detail and step == 10.0 and limit == 200.0
    cycles = np.array([(r["t"] - 59276) * 1440 / PER - 0.335 for r in rows])
    duration = np.array([r["s"] / 60 for r in rows])
    phase = np.arange(nphase) / nphase
    theta = 2 * np.pi * (cycles[None, :] / fold + phase[:, None])
    half = np.pi * duration / (PER * fold)
    amps = np.sin(theta) * np.sinc(half / np.pi)
    rates = abs(np.cos(theta) * np.sin(half))
    speed = np.arange(step / 2, 700, step)
    # Include support for the random night offset beyond the flat gamma prior.
    pad = step * np.ceil(TAIL_SIGMA * night / step)
    g = np.arange(-limit - pad, limit + pad + 0.01, step)
    assert speed.max() + limit + pad + TAIL_SIGMA * lib[3] <= VMAX
    # Trapezoid rule for the systemic velocity, including the endpoints.
    inside = abs(g) <= limit
    gw = np.log(np.where(abs(g[inside]) == limit, 0.5, 1.0))
    gw -= logsumexp(gw)
    width = len(cubes[0])
    totals = []
    drops = []
    by_night = []
    coherent = []
    gamma = []
    best = []
    predictions = []
    one_removed = []
    minus388 = []
    no_first_or_388 = []
    ids = np.array([r["exp"] for r in rows])
    assert list(days[ids == 326388]) == [59275] and labels[2] == 59275
    # Model at both brightness-cycle parities. Reserve the complete first night in
    # the predictive intervals, including the shared systematic on a new night.
    xfuture = [0.10, 0.20, 0.25, 0.35, 0.45, 0.50, 0.55, 0.65, 0.75, 0.80, 0.90]
    xpred = np.r_[cycles[:2], xfuture, np.array(xfuture) + 1]
    dur = np.r_[duration[:2], np.full(2 * len(xfuture), 5.0)]
    blur = np.hypot(night, lib[3])
    axis = np.arange(-1600.0, 1601.0, 2.0)
    # Test the effect of the one night sampling the opposite parity, and both weak nights.
    for j in range(nphase):
        lm = []
        for i, c in enumerate(cubes):
            vel = speed[:, None] * amps[j, i] + g
            ramp = np.broadcast_to((speed * rates[j, i] / dh)[:, None], vel.shape)
            assert ramp.max() <= c.shape[1] - 1 and np.max(abs(vel)) <= VMAX
            coords = np.array([ramp, (vel + VMAX) / dv])
            ll = np.array(
                [
                    map_coordinates(tab, coords, order=1, mode="nearest", prefilter=False)
                    for tab in c
                ]
            )
            lm.append(ll)
        lm = np.array(lm)

        def nightly(arr):
            a = arr.sum(0)
            if night:
                a = smooth_log(a, night / step)
            return a[:, :, inside]

        scores = np.array([nightly(lm[days == d]) for d in labels])
        full = scores.sum(0)
        h = full + gw
        totals.append(logsumexp(h, axis=(0, 2)) - np.log(width))
        gamma.append(logsumexp(h, axis=(0, 1)) - np.log(width * len(speed)))
        best.append(full.max())
        if detail:

            def collapse(a):
                return logsumexp(a + gw, axis=(-3, -2, -1)) - np.log(width * len(speed))

            drops.append(collapse(full - scores))
            by_night.append(collapse(scores))
            coherent.append(collapse(scores[-2:].sum(0)))
            one_removed.append([collapse(full - scores[0] + nightly(lm[[i]])) for i in [1, 0]])
            # Removing one spectrum changes the convolution for its entire night.
            no388 = full - scores[2] + nightly(lm[(days == 59275) & (ids != 326388)])
            minus388.append(collapse(no388))
            no_first_or_388.append(collapse(no388 - scores[0]))
            if line_for_predictions:
                a = logsumexp(h - scores[0], axis=0)
                prob = np.exp(a - a.max())
                yhat = np.sin(2 * np.pi * (xpred / fold + phase[j])) * np.sinc(dur / (PER * fold))
                pmf = []
                for u in yhat:
                    loc = speed[:, None] * u + g[inside]
                    k = np.rint((loc - axis[0]) / 2).astype(int)
                    pmf.append(np.bincount(k.ravel(), weights=prob.ravel(), minlength=len(axis)))
                predictions.append((a.max(), np.array(pmf)))
    lk = np.array(totals)
    h = logmean(lk, 1)
    allscore = logmean(h)
    # The two ellipsoidal choices differ by which star we see. Brightness maxima
    # at cycle .5 must coincide with velocity extrema. The two phase offsets are 0,.5.

    def window(half):
        centers = [0.0] if fold == 1 else [0.0, 0.5]
        integral = []
        for c in centers:
            mid = phase - c
            mid = (mid + 0.5) % 1 - 0.5
            inside = np.abs(mid) < half
            u = np.sort(np.r_[-half, mid[inside], half])
            z = np.interp(u, mid, h, period=1.0)
            integral.append(z.max() + np.log(np.trapezoid(np.exp(z - z.max()), u) / (2 * half)))
        return logmean(np.array(integral))

    model = dict(
        logZ=allscore,
        peak_logL=max(best),
        K=percent(speed, logsumexp(lk, axis=0)),
        gamma=percent(g[inside], logsumexp(gamma, axis=0)),
        phase=phase[h.argmax()],
        phase_logZ=h.tolist(),
        at_expected=h[0],
        top_hat=window(0.05),
        wide_phase=window(0.1),
        locked=h[0] if fold == 1 else logmean(h[[0, nphase // 2]]),
        upper_speed_mass=float(np.exp(logsumexp(lk[:, speed >= 650]) - logsumexp(lk))),
    )
    if detail:
        train = logmean(np.array(drops), 0)
        model["predict_omitted"] = {str(d): allscore - u for d, u in zip(labels, train)}
        model["omit"] = {str(d): u for d, u in zip(labels, train)}
        model["alone"] = {str(d): u for d, u in zip(labels, logmean(np.array(by_night), 0))}
        # At faint light the irradiated face may disappear entirely. A no-line
        # night has a likelihood ratio of one against the projected continuum.
        model["first_intermittent"] = np.logaddexp(allscore, train[0]) - np.log(2.0)
        model["minus388"] = logmean(np.array(minus388))
        model["minus388_no_first"] = logmean(np.array(no_first_or_388))
        model["minus388_locked"] = (
            float(minus388[0]) if fold == 1 else logmean(np.array(minus388)[[0, nphase // 2]])
        )
        model["two_strong"] = logmean(np.array(coherent))
        model["strong_locked"] = (
            float(coherent[0]) if fold == 1 else logmean(np.array(coherent)[[0, nphase // 2]])
        )
        model["free_vs_locked"] = model["logZ"] - model["locked"]
        model["omit_first_exposures"] = logmean(np.array(one_removed), 0).tolist()
        if predictions:
            peak = max(x[0] for x in predictions)
            pdf = sum(u * np.exp(v - peak) for v, u in predictions)
            pdf = gaussian_filter1d(pdf, blur / 2, axis=1, mode="constant", truncate=TAIL_SIGMA)
            model["new_night"] = [
                dict(cycle=x, duration=t, v=percent(axis, np.log(np.maximum(y, 1.0e-300))))
                for x, t, y in zip(xpred, dur, pdf)
            ]
        model["predict_wings"] = {
            str(k): logsumexp(h + wing_curve(rows, theta, fold, wing, k)) - logsumexp(h)
            for k in [400, 650, 900, 1200]
        }
    return model


def run():
    rows = sample()
    wing = absorb(rows)
    result = {}
    for key, line, noise, sky, jitter, night, step, n, dv, dh in [
        ("reference", 0, 1.0, False, 35.0, 25.0, 10.0, 96, 5.0, 12.0),
        ("sky", 0, 1.5, True, 35.0, 25.0, 10.0, 96, 5.0, 12.0),
        ("loose", 0, 1.5, True, 65.0, 45.0, 10.0, 96, 5.0, 12.0),
        ("gamma400", 0, 1.0, False, 35.0, 25.0, 10.0, 96, 5.0, 12.0),
        ("gamma600", 0, 1.0, False, 35.0, 25.0, 10.0, 96, 5.0, 12.0),
        ("Hbeta", 1, 1.0, False, 35.0, 25.0, 10.0, 96, 5.0, 12.0),
        ("fine", 0, 1.0, False, 35.0, 25.0, 5.0, 192, 2.5, 6.0),
    ]:
        lib = library(rows, line, noise, sky, jitter, dv, dh)
        a, b = [
            score(
                rows,
                lib,
                m,
                wing,
                step,
                n,
                night,
                key != "fine",
                float(key[5:]) if key.startswith("gamma") else 200.0,
            )
            for m in (1, 2)
        ]
        delta = {
            s: a[s] - b[s]
            for s in [
                "logZ",
                "peak_logL",
                "locked",
                "top_hat",
                "wide_phase",
                "first_intermittent",
                "two_strong",
                "minus388",
                "minus388_no_first",
                "minus388_locked",
                "strong_locked",
            ]
            if s in a
        }
        b["mass_function_if_stellar"] = (
            (2 * PER * 60) * np.array(b["K"]) ** 3 / (2 * np.pi * 1.3271244e11)
        ).tolist()
        if key != "fine":
            delta["omit_first_exposures"] = (
                np.array(a["omit_first_exposures"]) - b["omit_first_exposures"]
            ).tolist()
            for k in ["predict_omitted", "omit", "alone", "predict_wings"]:
                delta[k] = {s: a[k][s] - b[k][s] for s in a[k]}
        # H-beta uses pixels from the blue-wing spectra. Do not report a transfer to itself.
        if line == 1:
            for record in (a, b, delta):
                record.pop("predict_wings", None)
        result[key] = dict(
            gaussian_truncate_sigma=TAIL_SIGMA,
            short=a,
            long=b,
            delta=delta,
            paired_short_weights=dict(
                equal=expit(delta["logZ"]), skeptical=expit(delta["logZ"] - np.log(89))
            ),
        )
        if key == "fine":
            assert abs(delta["logZ"] - result["reference"]["delta"]["logZ"]) < 0.05
        print(
            key, delta["logZ"], delta["locked"], delta["top_hat"], a["K"][2], b["K"][2], flush=True
        )
        (Z / "alias26.json").write_text(
            json.dumps(result, allow_nan=False, indent=2), encoding="utf8", newline="\n"
        )


if __name__ == "__main__":
    run()
