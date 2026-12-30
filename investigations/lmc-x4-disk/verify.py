"""Offline replay. All numbers are recomputed from compact measurement ledgers."""

import numpy as np
import pandas as pd
from clock import ROOT, swift, blind_period, block, CAMPAIGN, slow
from wavefit import (
    load,
    initial,
    periodscan,
    timing_x,
    dial,
    predictions,
    summary,
    wrap,
)
from side import (
    ledger,
    onsky,
    residuals,
    jack,
    rivals,
    effects,
    physics,
    negatives,
    block_errors,
    drift,
)
from localize import centers
from calibrate import calibrate
from tests_clock import evaluate, compare
import optical, ground

TARGET = "4660300345280168192"


def near(a, v, tol=0.0001):
    np.testing.assert_allclose(a, v, rtol=0, atol=tol)


def show(d):
    return " ".join(f"{k}={v:.5g}" for k, v in d.items())


def development(x):
    for key, lo, hi, truth in [("her", 25, 50, 34.858), ("lmc", 20, 45, 30.370)]:
        t, y, e = swift(key)
        q = t < 58119
        P = blind_period(t[q], y[q], e[q], lo, hi)
        print(key, q.sum(), P)
        near(P[0], truth, 0.001)
    early = load()
    first = {k: v for k, v in early.items() if k < 14}
    p = initial(first)
    periods, power = periodscan(first)
    print(
        "Optical period, peak offsets, powers",
        p,
        periods[power.argmax(2)],
        power.max(2),
    )
    near(p[0], 0.70417)
    near(periods[power[:, 0].argmax(1)], [30.2804, 30.3513], 0.001)
    a, g, err, control = calibrate(early, x)
    print(
        "Calibration noise, scalar, traveler, correct phases, abs errors, off-source max",
        a,
        g,
        err,
        np.max(abs(control[1:]), axis=0),
    )
    assert list(a) == [4, 0, 256] and g == 256


def tess(data, x):
    rows, groups, c = summary(data)
    d, h, cost, q = evaluate(data, x)
    err = block_errors(rows)
    assert np.allclose(d, c)
    from wavefit import costs, trainshape

    smooth = np.zeros_like(x)
    a = costs(groups, smooth, trainshape(rows, groups, smooth))
    near([a[8:10, 2].mean(), a[10:, 2].mean()], [0.06183, 0.07589])
    print("Smooth-clock shape MSE", a[8:10].mean(0), a[10:].mean(0))
    pred = predictions(c, x)
    print("Group BAT | observed | forecast | sector jackknife | signed lower second")
    print(
        np.round(
            np.c_[
                timing_x()[:, :2],
                dial(c),
                pred[0],
                err,
                -(c[:, 3] * np.exp(2j * np.pi * x)).real,
            ],
            5,
        )
    )
    near(
        pred[0, 8:],
        [
            [-0.07585, -0.06994],
            [-0.04052, -0.03461],
            [-0.08636, -0.08045],
            [-0.09059, -0.08468],
            [-0.07915, -0.07324],
        ],
        0.00002,
    )
    sq, j, t, r = compare(c, x)
    print(
        "RMS by campaign Swift, smooth, fixed",
        np.array([np.sqrt(sq[:, CAMPAIGN == i].mean(1)) for i in range(4)]),
    )
    print(
        "RMS pooled reserve",
        np.sqrt(sq[:, 8:].mean(1)),
        "deletion gains",
        j,
        "tails",
        t,
        r,
        "linear residual slope",
        drift(c, x),
    )
    assert t == 4417 and r[1:] == (585, 6912) and j.min() < 0 < j.max()
    near(np.sqrt(sq[:, 8:].mean(1)), [0.0316, 0.0321, 0.0885])
    print(
        "Campaign waves, hands, squared errors steady / scalar / traveling, quadrature contrasts"
    )
    print(np.round(np.c_[abs(h), dial(h), cost, q], 5))
    near(cost[2:], [[0.1108, 0.0998, 0.0585], [0.1334, 0.1181, 0.0769]])
    near(q[2:], [[0.5648, -0.4586], [0.5369, -0.4282]])
    assert np.all(abs(h[:, :2]) > abs(h[:, 2:]) * [2, 1.5]) and np.all(
        abs(wrap(np.diff(dial(h), axis=1))) < 0.05
    )
    for opts in [
        dict(ap=1),
        dict(ap=2),
        dict(npc=0),
        dict(cut=0.24),
        dict(cut=0.43),
        dict(cubic=False),
    ]:
        co, _, s, _ = evaluate(data, x, **opts)
        assert np.all(s[:, :2] > s[:, 2:])
        print(
            "Variant",
            opts,
            "max hand shift",
            abs(wrap(dial(co) - dial(c))).max(0),
            "MSE",
            s[2:].round(5).ravel(),
        )
    for kw in [
        dict(eclipse=0),
        dict(pad=0),
        dict(sys=0),
        dict(emin=0, sys=0),
        dict(key="lmc", offset=0.5),
        dict(nh=1),
    ]:
        v = timing_x(**kw)[:, 0]
        a, _, b, f = compare(c, v)
        print("BAT", kw, round(float(np.sqrt(a[0, 8:].mean())), 5), b, f)
    j0 = evaluate(load() | load("reserve"), x)[0]
    assert compare(j0, x)[2] == 559
    loc = pd.concat([centers(k) for k in ["early", "reserve"]])
    loc = loc[loc.sector.isin(data)]
    coord = (
        loc.groupby([loc.sector.map(lambda s: CAMPAIGN[block(s)]), "map"])[["E", "N"]]
        .median()
        .values
    )
    print("Median east,north per campaign", coord.reshape(4, -1).round(3))
    assert np.max(np.linalg.norm(coord, axis=1)) < 5
    z = negatives(data, x)
    assert np.all(abs(z[0, [0, 1, 3]]) > abs(z[1:][:, [0, 1, 3]]).max(0))
    print("On vs off absolute", abs(z[0]), abs(z[1:]).max(0))
    print(
        "Lower second | upper 1,2 | lower 1,2 | lower/upper 2. Errors by sector, block, campaign."
    )
    for index, kw in enumerate(
        [
            {},
            dict(extended=True),
            dict(ap=1),
            dict(ap=2),
            dict(npc=0),
            dict(cubic=False),
            dict(smooth=True),
        ]
    ):
        w = residuals(data, np.zeros_like(x) if kw.pop("smooth", False) else x, **kw)
        stat = jack(w)
        M, loss = rivals(w)
        wins = (loss[:, :2] > loss[:, 2:]).sum(0)
        print(kw or "default / final row smooth", stat[0].round(5), loss.mean(0), wins)
        if index == 0:
            print(stat[1:], effects(w))
            near(stat[0], [0.08384, 0.27905, 0.19320, 0.02045, 0.08412, 0.43542])
            near(loss.mean(0), [0.07110, 0.07010, 0.06760])
            assert list(wins) == [14, 13]
    near(jack(residuals(data, x))[0, 0], 0.0838404, 0.00001)
    for width in [0.025, 0.045, 0.08]:
        z = physics(data, x, width=width)
        print("Physical", width, {k: round(float(v.mean()), 6) for k, v in z.items()})
        assert np.all(z["both"] < z["moving illumination"])
        if width == 0.045:
            near(
                [z["moving illumination"].mean(), z["both"].mean()], [0.07209, 0.06580]
            )


def transfer(data):
    """Retrospective external shape transfer. Fit a *single* static scale per survey.
    Amplitudes from early TESS, per band nuisance fits, same smooth clock for all.
    Compare with a freely re-scaled orbit fitted directly on the external band.
    """
    from wavefit import trainshape, summary, vec
    from optical import trig, subtract, proj, orbit, slow

    M = trainshape(
        *summary({k: v for k, v in data.items() if k < 61})[:2], np.zeros(13)
    )
    d = optical.get()
    u, t0 = optical.sample(d[d.id == TARGET])
    ground_data = ground.read()

    def measure(t, y, w, groups, base, delete=True):
        p = orbit(t)
        q = slow(t)
        F = trig(p[:, None] * np.arange(1, 7))
        D = trig(p[:, None] * [1, 2, 1, 2] + q[:, None] * [1, 1, -1, -1])
        X = np.c_[base, trig(q[:, None] * [1, 2, 3]), F]
        f = y * w
        fit = np.linalg.lstsq(np.c_[X, D] * w[:, None], f, rcond=None)[0]
        norm = np.hypot(*fit[-18:-16])
        d = F @ fit[-20:-8]
        A = proj(X * w[:, None])
        res = subtract(A, f)
        E = subtract(A, D * w[:, None]) @ vec(M).T * norm
        T = subtract(A, d[:, None] * trig(q) * w[:, None])
        opt = T @ np.linalg.lstsq(T, res, rcond=None)[0]
        errors = (res[:, None] - np.c_[E, opt]) ** 2
        result = errors.sum(0) / errors[:, 0].sum()
        if delete:
            held = []
            for j in np.unique(groups):
                k = groups != j
                alt = measure(t[k], y[k], w[k], groups[k], base[k], False)
                held.append(1 - alt[2] / alt[3])
            print(
                "Relative squared errors (steady, early scalar, moving, refit scalar)",
                result,
                "deleted relative gain over refit scalar",
                min(held),
                max(held),
            )
        return result

    out = [measure(u, t0, np.ones_like(u), np.floor((u - 56800) / 30), np.ones(len(u)))]
    for band in ("g", "V"):
        g = ground.nights(ground_data, band)
        X = pd.get_dummies(g.camera + g.season.astype(str), dtype=float).to_numpy()
        out.append(
            measure(g.t.values, g.f.values, np.sqrt(g.w.values), g.season.values, X)
        )
    return np.array(out)


def external():
    d = optical.get()
    gaia = {}
    assert len(d) == 5433
    for name, h in d.groupby("id"):
        g = optical.fit(*optical.sample(h))
        gaia[name] = g
        print(
            "Gaia",
            name,
            g["n"],
            round(float(g["a"]), 4),
            round(float(g["err"]), 4),
            g["tail"],
        )
    p = gaia[TARGET]
    assert len(gaia) == 29 and p["tail"] == 8022 and p["n"] == 167
    assert sum(v["a"] > p["a"] for v in gaia.values()) == 4
    near([p["a"], p["err"], p["eff"]], [2.35357, 1.6434, 0.57479])
    controls = [v["turn"] / v["dt"] for k, v in gaia.items() if k != TARGET]
    print(
        "Switch coefficient / deletion error",
        p["turn"] / p["dt"],
        min(controls),
        max(controls),
    )
    near(
        [p["turn"] / p["dt"], min(controls), max(controls)],
        [3.187, -1.227, 0.955],
        0.001,
    )
    print("Gaia pre-TESS", show(p))
    h = d[d.id == TARGET]
    for kw in [dict(log=True), dict(extended=True), dict(binwidth=60)]:
        print(kw, show(optical.fit(*optical.sample(h), **kw)))
    for b in ["bp", "rp"]:
        print(b, show(optical.fit(*optical.sample(h, b))))
    print("All Gaia G", show(optical.fit(*optical.sample(h, end=60000))))
    u = h[h.strict.notna() & (h.t_g < 58324)]
    print("Flag-zero", show(optical.fit(u.t_g.values, u.strict.values)))
    d = ground.read()
    assert len(d) == 9280
    for b in ["g", "V"]:
        t = ground.nights(d, b)
        v = ground.ground_fit(t)
        print("ASAS-SN", b, show(v), "window", ground.annual(t))
        if b == "g":
            assert v["n"] == 1921 and v["tail"] == 78 and v["null"] == 1024
            near([v["a"], v["err"], v["eff"]], [0.01950, 0.01310, 0.46748])
            for opt in [dict(extra=True), dict(robust=True), dict(unweighted=True)]:
                print(opt, show(ground.ground_fit(t, **opt)))
            for camera in t.camera.unique():
                print("drop", camera, show(ground.ground_fit(t[t.camera != camera])))
        else:
            assert v["n"] == 394 and v["tail"] == 46


if __name__ == "__main__":
    info = ledger()
    data = onsky()
    totals = info[info.sector.isin(data)][["total", "finite", "used", "bins"]].sum()
    print("On sky", totals)
    assert len(data) == 38 and list(totals) == [240516, 235754, 192160, 41021]
    for r in info.itertuples():
        if r.sector in data:
            assert len(data[r.sector][0]) == r.bins
    x = timing_x()[:, 0]
    development(x)
    tess(data, x)
    external()
    result = transfer(data)
    near(result[:, 2:], [[0.63647, 0.92155], [0.92088, 0.98400], [0.97372, 0.99356]])
    print(
        "PASS | 38 sky sectors, 13 BAT groups, 29 Gaia sources. Shape passed, shared wander and both external lower-wave tests failed."
    )
