"""Offline numerical replay. No network, input cache or plotting required."""

from pathlib import Path
import hashlib
import numpy as np
from velocity import BATSE, GBM, VELA, Pieces, delay, speed, eclipse
from calibrate import simulate, score_null
from stress import stats, level, versions
from forecast import clocks, scores, shifted
from blocks import covariance, dates, delete, joint_delete, mixed, scale, sign_test
from flares import Days, recurrence, yearly
from alternatives import (
    cross,
    held,
    leave,
    recut,
    spin_budget,
    spin_clock,
    spin_steps,
    flexible,
    cut,
)

HERE = Path(__file__).resolve().parent
HASHES = {
    "early": "abcfdfa06fd0a3856319518892af7d7c8df89a3fe431ee75f0f3403452e281eb",
    "late": "5d5229a631e713c736e84b3b88a10af2ed1693c2cd333c2edd76732aa2265756",
    "swift": "f05ff49234ca410bbdd326c459c816be6bc1fa582d08e27b05e1a35ad8f1bb5b",
    "eclipse": "a56b7fef9cd498bc878fd4d616be6eb0774ef60272c1cdcd19fec5e743b78779",
    "control": "44f57629bfbc13662222322b2f26eebc763b4522c5e3f2ae40741ca3f61156a8",
}


def data():
    with np.load(HERE / "series.npz", allow_pickle=False) as z:
        assert set(z.files) == set(HASHES)
        vals = []
        for key, digest in HASHES.items():
            a = z[key]
            assert hashlib.sha256(a.tobytes()).hexdigest() == digest, key
            assert np.isfinite(a).all()
            vals.append(a)
    return vals


def check(a, b, tol=0.005):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0.0)


def calibration(sw, v):
    period, mid = eclipse(*sw.T)
    dt = (mid - VELA[0] + VELA[1] / 2) % VELA[1] - VELA[1] / 2
    print("Vela eclipse", period, dt)
    check([period, dt], [8.964165, 0.20589], 0.0001)
    tests = list(simulate(v))
    got = np.r_[
        [o[0] - GBM[0] for _, (o, c) in tests[:3]], [o[-1] for _, (o, c) in tests[3:]]
    ]
    print("Shift and curvature injections", got)
    check(got, [-1.02, -0.05, 0.94, 0.66, -1.35, -3.10], 0.012)
    noise = score_null(v)
    print("Vela score center, spread, cutoff and null / two injection counts", noise)
    check(noise[-1], [27, 1979, 2048], 1)
    e = 0.462
    at_peri = (
        368.3
        * 2
        * np.pi
        * np.sqrt((1 + e) / (1 - e))
        * np.cos(np.deg2rad(310.4))
        / (GBM[1] * 86400)
    )
    check(299792.458 * speed(GBM[0], 0.001, GBM), 299792.458 * at_peri, 0.00001)


def dates_check(x, r):
    from scipy.optimize import least_squares

    assert np.all(x[:, 9] <= 59927) and np.all(r[:, 9] > 59927)
    for row, orb in enumerate([BATSE, GBM]):
        a = np.vstack([x, r])
        t, y, s, dt, ref = a[a[:, 5] == row, :5].T
        check(ref, speed(t, dt, orb), 1e-12)
    a = x[x[:, 5] == 1]
    t = a[:, 0]
    measured = a[:, 8] + delay(t, *GBM)
    f = least_squares(
        lambda z: measured
        - delay(t, GBM[0] + z[0], GBM[1] + 0.001 * z[1], GBM[2] + z[2]),
        [0.0, 0.0, 0.0],
    )
    assert f.success and np.max(abs(f.fun)) < 0.004
    print(
        "GBM time reconstruction extremes and effective offsets",
        max(abs(a[:, 8])),
        max(abs(r[:, 8])),
        f.x,
    )
    check([max(abs(a[:, 8])), max(abs(r[:, 8]))], [1.094, 1.296], 0.001)


def gain(c):
    print("sum", c.sum(axis=1), "orbit wins over rivals", (c > c[0]).sum(axis=1))
    diff = c - c[0]
    print(
        "extra cost and orbit scatter",
        diff.sum(axis=1),
        diff.std(axis=1) * np.sqrt(c.shape[1]),
    )


def forecasts(x, r, sw):
    a, b = Days(sw[sw[:, 0] <= 59927]), Days(sw[sw[:, 0] > 59927])
    assert [len(a.t), len(a.blocks), len(b.t), len(b.blocks)] == [5925, 153, 901, 25]
    for floor in (0.08, 0.25):
        u, v = Pieces(x[:, :6], floor=floor), Pieces(r[:, :6], floor=floor)
        assert (len(u.t), len(v.t), len(u.blocks), len(v.blocks), v.dof) == (
            2567,
            432,
            198,
            35,
            362,
        )
        p = clocks(u)
        print("training", floor, p, "passage 189", dates(p.T, 189))
        if floor == 0.08:
            check(
                dates(p.T, 189),
                [61369.851, 61369.621, 61368.822, 61370.549, 61367.117],
                0.002,
            )
        c = scores(v, p)
        gain(c)
        check(
            c.sum(axis=1),
            (
                [3594.68, 3580.88, 3795.94, 3830.33, 6155.14]
                if floor == 0.08
                else [1276.29, 1274.88, 1322.57, 1325.26, 1842.19]
            ),
            0.15,
        )
        assert (c[2] > c[0]).sum() == 21 and (c[4] > c[0]).sum() == 32
        print("late pulse time shifts", [shifted(v, o)[0] for o in p])
        for q in p[:4]:
            k = scale(v, q)
            residual = v.obs - k[0] * v.template(q)
            print("scale, SE, profiled cost", *k, residual @ residual)
        y = [b.compare(q, a.ref(q)) for q in p]
        c = np.stack([t[0] for t in y])
        print("late Swift shifts and early lags", np.array([t[1:] for t in y]))
        gain(c)
        if floor == 0.08:
            check(c.sum(axis=1), [0.48943, 0.51884, 0.75603, 0.53426, 1.06576], 0.0001)
            check([t[1] for t in y], [0.1595, 0.3445, 0.9892, -0.3991, 1.5781])
            assert (c[2] > c[0]).sum() == 22
            for yr in np.arange(59927, 61313, 365.25):
                mask = (b.mu >= yr) & (b.mu < yr + 365.25)
                print("late year", yr, mask.sum(), c[:, mask].sum(axis=1))
            for days in [365.25, 730.5]:
                z = joint_delete(x, r, sw, days)
                print(
                    "paired deletions",
                    len(z),
                    "scatter",
                    z.std(axis=0) * np.sqrt(len(z) - 1),
                    "min gains",
                    z[:, [0, 2], 2].min(axis=0),
                )
                assert np.all(z[:, [0, 2], 2] > 0)
                check(
                    z.std(axis=0)[3, 2] * np.sqrt(len(z) - 1),
                    0.171 if days < 400 else 0.227,
                    0.003,
                )
    print("published epoch residuals, days, observed minus pulse fit")
    for q in clocks(level(np.vstack([x, r]))):
        print(
            q,
            np.array([43906.06, 48802.79, 53531.65])
            - dates(q, np.array([-232, -114, 0])),
        )


def flare_sensitivity(sw, p):
    for h, m in [(h, 24) for h in (4, 6, 8, 10, 14)] + [
        (8, m) for m in (5, 12, 18, 30, 36)
    ]:
        a, b = Days(sw[sw[:, 0] <= 59927], m), Days(sw[sw[:, 0] > 59927], m)
        c = np.stack([b.score(q, a.ref(q, h)) for q in p])
        print(
            "harmonics, minimum days, wins, n, cost",
            h,
            m,
            sum(c[2] > c[0]),
            len(b.mu),
            c.sum(axis=1),
        )
        assert c[2].sum() > max(c[0].sum(), c[1].sum())
    d = Days(sw)
    for h in (4, 6, 8, 10, 14):
        o, s, c = recurrence(d, h)
        print("direct flare recurrence", h, o, s, c)
        if h == 8:
            check([o[2], s[1]], [-1.824, 0.465])
    for start in (55058, 56120):
        print("dropping early Swift", start, recurrence(Days(sw[sw[:, 0] > start])))
    print("two-year lags against forecasts")
    for q in p[[0, 2]]:
        print(yearly(d, q, Days(sw[sw[:, 0] <= 59927]).ref(q)))


def pulse_sensitivity(a):
    v = level(a)
    q, c = v.fit()
    check(q, [53531.82145, 41.477049, -1.7397], 0.0003)
    print(
        "pulse loss in s/yr and local time in yr",
        -q[-1] * 31.5576,
        q[1] / (-q[-1] * 1.0e-6 * 365.25),
    )
    for mission in [0, 1]:
        w = level(a[a[:, 5] == mission])
        p, _ = w.fit()
        print("mission", mission, p, covariance(w, p, 365.25)[0])
    batse = a[a[:, 5] == 0]
    for first in [0, 48729.5, 49094.5]:
        w = level(batse[batse[:, 0] > first])
        p, c = w.fit()
        print(
            "BATSE start cut, derivative, loss at -1.98",
            first,
            p[2],
            w.fit(D=-1.98)[1] - c,
        )
    for label, w, opt in versions(a):
        p, g, c = stats(w, **opt)
        print(label, len(w.t), p, g[1:], c)
        if label == "floor":
            check(g[1:], [1.08, 71.59, 56.35], 0.02)
    for days in (41.48, 166, 365.25, 730.5):
        print("cluster scale", days, covariance(v, q, days)[0])
        for D in [-3.7, 0.0, -1.98]:
            trials = [sign_test(v, D, days, u)[2] for u in [0.0, 0.25, 0.5, 0.75]]
            print("score null", days, D, trials)
            if D == -3.7:
                assert max(trials) < 30
            if D == 0.0 and days == 730.5:
                assert max(trials) > 500
    for days in [365.25, 730.5]:
        z, err = delete(v, days)
        print("nonlinear jackknife", days, z.min(axis=0), z.max(axis=0), err)
        if days < 400:
            check(err[2], 0.536)
    for D in [None, -3.7, 0.0, -1.98]:
        print("mission shift", D, mixed(v, D))
    for h in [3, 4, 5, 6, 8]:
        for split in [False, True]:
            print("wave", h, split, flexible(v, h, split))
    rows = np.array(list(recut(a)))
    print(
        "excluded phase, width, n, information fraction, derivative, scale, fast and steady costs",
        rows,
    )
    check(rows[1, 3:6], [0.154, -4.137, 0.806], 0.01)
    for w in [0.015, 0.035, 0.05, 0.08, 0.12]:
        u = level(a[cut(a, -0.04, w)])
        print(
            "flare cut",
            w,
            "free shape",
            stats(u, shape=True)[0][2],
            "robust",
            stats(u, robust=True)[0][2],
            "harmonic 3 to 6",
            [flexible(u, h)[0][-1] for h in (3, 4, 5, 6)],
        )


def evolution(x, r, sw):
    u, lag = spin_clock(Days(sw[sw[:, 0] <= 59927]))
    print("earlier Swift clock anchored to INTEGRAL", u, lag)
    check([*u[1:], lag], [41.48191, -2.80254, -1.43154], 0.0003)
    for floor in [0.08, 0.25]:
        c = held(x, r, sw, floor)
        print(
            "unchanged vs re-timed. No stream, then 3/4/5/6/8 harmonics",
            c.sum(axis=1).reshape(-1, 2),
        )
        print("wins", np.sum(c[::2] > c[1::2], axis=1))
        assert np.all(c[::2].sum(axis=1) > c[1::2].sum(axis=1))
        if floor == 0.25:
            check(
                c.sum(axis=1)[[0, 1, 6, 7]], [1842.19, 1273.11, 1445.11, 1257.20], 0.04
            )
    print(
        "quiet interval",
        spin_steps(x[(x[:, 0] > 55400) & (x[:, 0] < 58400)], u, lag=lag),
    )
    for key, z in spin_budget(x, r, sw):
        print(key, z if key == "base" else z[1:4, [3, 5]].T)
    u = cross(x, r, sw)
    print("cross", u)
    check(u[[3, 4, -2, -1]], [0.9654, 0.00058, 41.4716, 1.6949])
    for days in [365.25, 730.5]:
        d = leave(x, r, sw, days)
        s = d.std(axis=0) * np.sqrt(len(d) - 1)
        print("paired spin jackknife", len(d), s, d.min(axis=0), d.max(axis=0))
        assert d[:, 8].min() > 90
        check(s[[-2, -1]], [10.75, 5.43] if days < 400 else [10.92, 5.76], 0.04)


def main():
    np.set_printoptions(precision=6, suppress=True)
    x, r, sw, ev, control = data()
    assert list(map(len, [x, r, sw, ev, control])) == [2571, 437, 6979, 6598, 2230]
    calibration(ev, control)
    dates_check(x, r)
    forecasts(x, r, sw)
    flare_sensitivity(sw, clocks(Pieces(x[:, :6])))
    pulse_sensitivity(np.vstack([x, r]))
    evolution(x, r, sw)
    print("GX 301-2 offline replay passed")


if __name__ == "__main__":
    main()
