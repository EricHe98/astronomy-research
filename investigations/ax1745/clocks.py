"""One physical contact per orbit. Times in seconds from the 2015 egress (TDB)."""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
T0 = 57114.66871
P = 30063.6292
D = -4.03e-11
DUR = 1419.0
DAY = 86400.0


def pred(n):
    return P * n + 0.5 * P * D * n * n


def history():
    return pd.read_csv(ROOT / "historical.csv", dtype={"obsid": str})


def cycles(start, end, margin=0):
    for n in range(round(start / P) - 1, round(end / P) + 2):
        if start - margin <= pred(n) <= end + margin:
            yield n


import json
from scipy.special import xlogy

HALF = 650
LIMIT = 360


def frames(stem):
    rows = json.loads((ROOT / "products.json").read_text("utf8"))[stem]
    with np.load(ROOT / "counts.npz") as f:
        for r in rows:
            key = stem + "_" + r["key"]
            if key in f:
                d = f[key].astype(float)
                d[0] *= 0.001
                yield r, d
            else:
                yield r, None


def cut(r, d, at):
    """First edge in seconds from T0, then live and count arrays."""
    origin = int(round(at)) - HALF
    v = np.zeros((len(d) if d is not None else 6, 2 * HALF))
    if d is not None:
        off = origin - r["left"]
        a = max(-off, 0)
        b = min(2 * HALF, d.shape[1] - off)
        if b > a:
            v[:, a:b] = d[:, a + off : b + off]
    return origin, v


def measure(v, channel=1, down=False):
    # Change point on the TDB second grid, two means, GTI-weighted.
    live, count = v[0], v[channel]
    if down:
        live, count = live[::-1], count[::-1]
    n = len(live)
    k = np.arange(HALF - LIMIT, HALF + LIMIT + 1)
    E = np.r_[0, np.cumsum(live)]
    Y = np.r_[0, np.cumsum(count)]
    a, b = E[k], E[-1] - E[k]
    x, y = Y[k], Y[-1] - Y[k]
    left = x / a.clip(1e-6)
    right = y / b.clip(1e-6)
    ok = (a >= 180) & (b >= 180) & (E[k + 20] - E[k - 20] >= 36)
    if not ok.any():
        return None
    gain = 2 * (xlogy(x, left) + xlogy(y, right) - xlogy(Y[-1], Y[-1] / E[-1]))
    score = np.where(ok, gain * np.sign(right - left), -np.inf)
    j = int(np.argmax(score))
    region = k[score >= score[j] - 4]
    h = k[j]

    def rate(l, u):
        return (Y[u] - Y[l]) / max(E[u] - E[l], 1)

    # Reject bursts / transient post-step peaks or an isolated pre-step dip.
    mid = 0.5 * (left[j] + right[j])
    sustain = (
        rate(0, h // 2) < mid
        and rate(h // 2, h) < mid
        and rate(h, (n + h) // 2) > mid
        and rate((n + h) // 2, n) > mid
    )
    return dict(
        step=int(n - h if down else h),
        score=float(score[j]),
        low=float(left[j]),
        high=float(right[j]),
        width=int(np.ptp(region)),
        sustain=bool(sustain),
        live=float(E[-1]),
    )


def accept(s):
    return (
        s is not None
        and s["score"] >= 50
        and s["high"] >= 2 * s["low"]
        and s["sustain"]
        and s["width"] <= 80
    )


def validation():
    hist = history().set_index("cycle")
    rng = np.random.default_rng(1745)
    detected = []
    null = []
    injected = []
    for r, d in frames("calibration"):
        for n in cycles(r["start"], r["end"]):
            center = pred(n) + rng.uniform(-150, 150)
            org, v = cut(r, d, center)
            fit = measure(v)
            err = (
                org + fit["step"] - (hist.loc[n, "egress"] - T0) * DAY
                if fit
                else np.nan
            )
            detected.append((r["obsid"], n, err, accept(fit), fit))
        # Outside eclipse plus 300 s buffer. Disjoint null windows.
        for center in np.arange(r["left"] + HALF, r["end"] - HALF, 2 * HALF):
            phase = center - pred(round(center / P))
            if -DUR - HALF - 300 <= phase <= HALF + 300:
                continue
            org, v = cut(r, d, center)
            if v[0].sum() < 1200:
                continue
            q = measure(v)
            null.append(
                (
                    r["obsid"],
                    center,
                    q["score"],
                    q["high"] / max(q["low"], 1e-5),
                    accept(q),
                )
            )
            for factor in [1.0, 0.1, 0.025]:
                for rise in [2, 10, 30]:
                    for repeat in range(4):
                        # Thin the actual counts, retaining correlated dips and flares.
                        edge = HALF + rng.uniform(-180, 180)
                        hi = rng.uniform(0.12, 0.35)
                        p = factor * (
                            hi
                            + (1 - hi)
                            * np.clip(
                                0.5 + (np.arange(2 * HALF) + 0.5 - edge) / rise, 0, 1
                            )
                        )
                        sim = [v[0], rng.binomial(v[1].astype(int), p)]
                        s = measure(sim)
                        err = s["step"] - edge if s else np.nan
                        injected.append(
                            (
                                r["obsid"],
                                factor,
                                rise,
                                err,
                                accept(s),
                                accept(s) and abs(err) <= 20,
                            )
                        )
    return (
        detected,
        pd.DataFrame(null, columns="obsid center score ratio pass_gate".split()),
        pd.DataFrame(injected, columns="obsid factor rise err pass_gate good".split()),
    )


def contacts(stem):
    for r, d in frames(stem):
        for n in cycles(r["start"], r["end"], HALF):
            org, v = cut(r, d, pred(n))
            s = measure(v)
            ent, w = cut(r, d, pred(n) - DUR)
            ing = measure(w, down=True)

            def lag(t):
                return org + t["step"] - pred(n) if t else np.nan

            yield dict(
                obsid=r["obsid"],
                inst=r["inst"],
                key=r["key"],
                cycle=n,
                accepted=accept(s),
                live=v[0].sum(),
                lag=lag(s),
                score=s["score"] if s else np.nan,
                low=s["low"] if s else np.nan,
                high=s["high"] if s else np.nan,
                width=s["width"] if s else np.nan,
                sustain=s["sustain"] if s else False,
                hard=lag(measure(v, 2)),
                annulus=lag(measure(v, 3)),
                core=lag(measure(v, 5)),
                bg=accept(measure(v, 4)),
                ingress=ent + ing["step"] - pred(n) + DUR if ing else np.nan,
                ing_ok=accept(ing),
                a=lag(measure(v, 6)) if len(v) > 6 else np.nan,
                b=lag(measure(v, 7)) if len(v) > 6 else np.nan,
            )
