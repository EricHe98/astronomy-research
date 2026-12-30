"""Countermodels, group sign tests and the independent archive comparisons."""

from forecast import late_test
from calibrate import (
    perturb,
    ROOT,
    TARGET,
    stat,
    model,
    O,
    errors,
    select,
    plate,
    groups,
    load,
    ls,
    clean,
    sky,
    fit,
)
from hip import hip_fit
import numpy as np
import pandas as pd

NAMES = list(O)[2:]


def sample():
    return pd.concat((load("early"), load("late")), ignore_index=True)


def scramble(d, name, n=32768):
    """Signed, visibility-group wild null after projecting the five plate columns."""
    w = 1 / errors(d)
    x = plate(d) * w[:, None]
    z = clean(x, w * model(d, name))
    r = clean(x, w * d.al.values)
    blocks = np.bincount(groups(d), weights=z * r)
    rng = np.random.default_rng(785836)
    v = rng.choice([-1, 1], (n, len(blocks))) @ blocks
    return int((v >= blocks.sum() - 1.0e-10).sum())


def field(name):
    a = load("controls")
    rows = [dict(id=key, **stat(select(v), name)) for key, v in a.groupby("source_id")]
    return pd.DataFrame(rows)


def tests():
    d = sample()
    packed = pd.read_csv(ROOT / "forecast.csv")
    h = load("hip")
    rows = []
    for i, row in packed.iterrows():
        name = row.star
        a = select(d, name)
        s = stat(a, name)
        c = field(name)
        f = max(1, np.quantile(abs(c.score), 0.68))
        late = a[a.mjd >= 58120]
        now = late_test(late, name, row)
        pred = now["prediction"]
        hs = hip_fit(h, name, row.axis)
        rows.append(
            dict(
                star=name,
                alpha=s["axis"],
                error=s["error"] * f,
                score=s["score"] / f,
                inflation=f,
                tail=sum(c.score >= s["score"]),
                abs_tail=sum(c.axis >= s["axis"]),
                gain_tail=sum(c.gain >= s["gain"]),
                flips=scramble(a, name),
                min_y=s["axis_yearlo"],
                max_y=s["axis_yearhi"],
                late=now["zero"] - pred,
                reverse=now["reverse"] - pred,
                fixed=now["zero_fixed"] - now["prediction_fixed"],
                hip=hs["chi0"] - hs["test"] if hs else np.nan,
            )
        )
    tab = pd.DataFrame(rows)
    p = (tab["tail"].values[1:] + 1) / 65
    order = np.argsort(p)
    holm = np.empty_like(p)
    holm[order] = np.minimum(1, np.maximum.accumulate(np.arange(5, 0, -1) * p[order]))
    tab["holm"] = np.r_[np.nan, holm]
    return tab


def adddata(a):
    q = pd.read_csv(ROOT / "light.csv", dtype={"transit_id": str})
    return a.merge(q, on="transit_id", how="left", validate="one_to_one")


def variants():
    raw = sample()
    d = select(raw, TARGET)

    def trial(tag, a=d, **kw):
        return dict(variant=tag, **stat(a, **kw))

    cases = [trial("baseline")]
    for m in ["agis_al", "all_al"]:
        cases.append(trial(m, select(raw, TARGET, m)))
    # Retain the AGIS-preferred member of split/duplicate transits.
    close = d.mjd.diff().fillna(1).gt(1 / 1440).cumsum()
    single = d.loc[d.agis.groupby(close).idxmax().values]
    cases.append(trial("deduplicate", single))
    cases.append(trial("equal weight", err=np.full(len(d), 0.22)))
    g = groups(d)
    cases.append(trial("equal group", err=0.22 * np.sqrt(np.bincount(g)[g])))
    for v in (0, 0.2, 0.35):
        cases.append(trial("floor " + str(v), err=errors(d, v)))
    x = plate(d)
    t = x[:, 2:4]
    deg = np.deg2rad(d.angle.values)
    corr = np.c_[
        np.ones(len(d)),
        np.sin(2 * deg),
        np.cos(2 * deg),
        np.sin(3 * deg),
        np.cos(3 * deg),
    ]
    for label, extra in [
        ("chromaticity", d.color.values),
        ("acceleration", t * ((d.mjd.values - 57800) / 365.25)[:, None]),
        ("angle", corr),
        ("angle+color", np.c_[corr, d.color]),
    ]:
        cases.append(trial(label, design=np.c_[x, extra]))
    # Huber reweighting is a stress test. Deletions hold the final weights fixed.
    w = 1 / errors(d)
    X = np.c_[x, model(d)]
    for _ in range(15):
        u = d.al.values - X @ ls(w[:, None] * X, w * d.al.values)
        w = np.sqrt(np.minimum(1, 1.5 * errors(d) / np.maximum(abs(u), 1e-9))) / errors(
            d
        )
    cases.append(trial("robust", err=1 / w))
    q = adddata(d)
    for bands in [["g_mag"], ["g_mag", "bp_mag", "rp_mag"]]:
        s = q.dropna(subset=bands)
        v = s[bands].values
        # Variable source with arbitrary sky vector proportional to contemporaneous light.
        m = 10 ** (-0.4 * (v - np.median(v, axis=0))) - 1
        cases.append(
            trial(
                "disk " + str(len(bands)),
                s,
                design=np.column_stack([plate(s)] + [sky(s) * u[:, None] for u in m.T]),
            )
        )
    return pd.DataFrame(cases)


def circles(d, period, angle=False):
    # Same plate plus either two phase quadratures at fixed inclination/node or free sky ellipse.
    t = d.mjd.values
    if angle:
        phase = 2 * np.pi * (t - 57800) / period
        s = sky(d)
        b = np.c_[s * np.cos(phase)[:, None], s * np.sin(phase)[:, None]]
    else:
        o = O[TARGET][1:]
        b = np.column_stack(
            [
                model(d, els=(period, o[1] + shift * period, *o[2:]))
                for shift in [0, 0.25]
            ]
        )
    w = 1 / errors(d)
    X = np.c_[plate(d), b]
    beta = ls(w[:, None] * X, w * d.al.values)
    res = w * (d.al.values - X @ beta)
    return beta, res @ res


def field_check():
    # Transfer a constant and a color coefficient from the *other* 63 stars to
    # each control. Carry the primary's published geometry through the same cut.
    from detector import field_offsets

    coeff = field_offsets()[:, :2]
    g = load("controls")
    out = []
    for i, (_, a) in enumerate(g.groupby("source_id")):
        v = select(a)
        v.al -= np.c_[np.ones(len(v)), v.color] @ np.median(
            np.delete(coeff, i, axis=0), axis=0
        )
        out.append(stat(v))
    return pd.DataFrame(out)


def detection(v, Y):
    """Columns are separate signals on one field star, or an observed null."""
    X = plate(v)
    w = 1 / errors(v)
    orb = model(v)
    t = v.mjd.values

    def solve(k):
        A = X[k] * w[k, None]
        p = clean(A, orb[k] * w[k])
        b = Y[k] * w[k, None]
        return (p @ b) / (p @ p), 1 / np.linalg.norm(p)

    a, s = solve(np.ones(len(v), bool))
    B = clean(X * w[:, None], Y * w[:, None])
    r = B - clean(X * w[:, None], w * orb)[:, None] * a
    sig = np.maximum(1, np.sqrt(np.sum(r * r, axis=0) / (len(v) - 6))) * s
    for group in [groups(v), np.floor((t - 56800) / 365.25)]:
        ds = np.array(
            [solve(group != j)[0] for j in np.unique(group) if (group != j).sum() >= 7]
        )
        sig = np.maximum(sig, np.std(ds, axis=0) * np.sqrt(len(ds) - 1))
    stable = ds.min(axis=0) > 0
    if min(sum(t < 58120), sum(t >= 58120)) < 8:
        return np.zeros(len(a), bool)
    before = solve(t < 58120)[0]
    after = solve(t >= 58120)[0]
    return (a / sig > 3) & stable & (before > 0) & (after > before / 2)


def completeness(seed=290071, n=32):
    # Replay the full strong-signal gate on the same perturbations as calibrate.inject.
    # The 95th percentile of control scores (1.87) is below 3 and no extra
    # inflation applied to the primary. The two signs must both be positive.
    gen = np.random.default_rng(seed)
    N = 0
    rows = []
    for key, q in load("controls").groupby("source_id"):
        v = select(q)
        z, signal = perturb(v, gen, n)
        y = v.al.values[:, None]
        if min(sum(v.mjd < 58120), sum(v.mjd >= 58120)) >= 8:
            N += 1
        hits = detection(
            v,
            y
            + np.column_stack([z * signal, z * 0.25, z * 0.55, np.zeros((len(v), 1))]),
        )
        rows.append(
            [
                sum(hits[:n]),
                sum(hits[n : 2 * n]),
                sum(hits[2 * n : 3 * n]),
                int(hits[-1]),
            ]
        )
    return N, np.array(rows)
