"""Replay the HD 144548 measurement offline. Use --full for simulations and stresses."""

import argparse
import hashlib
from pathlib import Path
import numpy as np
from motion import fit, search, inner_period, centers, scans, T0, Y, velocity, A15
from eclipses import timings, H, REF
from compare import (
    events,
    alternative,
    continuous,
    cycles,
    blends,
    rivals,
    stress,
    blocks,
)
from reserve import inner, gain, test, locate, CHEOPS_SPEED
from calibrate import forecast, sims, implants, clock
from gravity import three

DIR = Path(__file__).resolve().parent
KMS = 0.3075 * 149597870.7 / 86400


def data():
    with np.load(DIR / "readings.npz", allow_pickle=False) as z:
        d = {k: z[k] for k in z.files}
    h = hashlib.sha256()
    for key in sorted(d):
        h.update(key.encode() + np.ascontiguousarray(d[key], dtype="<f8").tobytes())
    assert (
        h.hexdigest()
        == "9464fc9adce5af9b209abf0f48344ff61d4250e16bbd3a41faf04526f3846f90"
    )
    return d


def main(full):
    d = data()
    rv, sky, k, g, tess = [d[v] for v in ["rv", "sky", "k", "g", "tess"]]
    print({n: len(a) for n, a in d.items()})
    assert len(rv) == 19 and len(sky) == 54 and len(tess) == 12535 and len(k) == 109176
    print("Gaia G range", np.ptp(g[:, 1]), "RVS broadening span", np.ptp(rv[:, 3]))
    ps, count = search(rv)
    print("RV search, exceedances", ps, count)
    peak = inner_period(k)
    assert abs(peak[0] - 2 * H) < 0.01 and abs(ps[0, 0] - 33.945) < 0.34 and count == 0
    print("ACF peaks", peak)
    c, p, e = fit(rv, sky)
    z, p0, _ = fit(rv, sky, 0.0)
    print("development", c, p, e, "fixed", z, p0)
    assert abs(z - c - 22.69) < 0.05 and abs(p[3] - 9.065) < 0.01
    for a, b, kw in [
        (rv, None, {}),
        (None, sky, {}),
        (rv, sky, dict(k2=False)),
        (rv, sky, dict(k2=False, old=False)),
        (rv, sky, dict(free=True)),
        (rv, sky, dict(ast=0.15, v0=5)),
    ]:
        cost, q, err = fit(a, b, **kw)
        print(
            "development variants",
            a is not None,
            b is not None,
            kw,
            round(q[3], 3),
            round(err[3], 3),
            round(fit(a, b, 0, **kw)[0] - cost, 2),
        )
    print(
        "RV residual SD",
        np.std(velocity(rv[:, 0], p) - rv[:, 1]),
        np.std(velocity(A15[:, 0], p) - A15[:, 1]),
    )
    sk = sky[np.isfinite(sky[:, 6])].copy()
    sk[:, 3] = sk[:, 6]
    ag = fit(rv, sk)
    print("AGIS", len(sk), ag[1][3], fit(rv, sk, 0)[0] - ag[0])
    print(
        "Gap",
        tess[:, 0][np.argmax(np.diff(tess[:, 0])) : np.argmax(np.diff(tess[:, 0])) + 2],
    )
    print(
        "Largest TESS spacing near rear eclipse (min)",
        1440 * np.diff(tess[abs(tess[:, 0] - 5965.1) < 0.99, 0]).max(),
    )
    for model in (p, p0):
        print("forecast", centers(model))
        ref, obs, r, z = inner(tess, model)
        print("O-C", len(r), np.std(r))
        assert len(r) == 18 and abs(np.std(r) - (1.054 if model is p else 3.170)) < 0.03
    print("Sustained minimum", locate(tess))
    best, trials = test(tess, p)
    u = best[0]
    score = gain(u, p, p0)
    print("TESS time, normalized speed, speed, gain", u[:2], u[1] * KMS, score)
    print(
        "assignment range",
        [(round(float(q[0][1]), 5), round(float(q[1] * 1e3), 3)) for q in trials],
    )
    assert abs(u[0] - 5965.1) < 0.012 and abs(u[1] - 0.2274) < 0.002 and 18 < score < 21
    assert 5963.66 - 0.04 < u[0] < 5965.59 + 0.04
    for rate in [None, 0]:
        late = fit(rv, sky, rate, late=(5965.10, 0.2273, 0.04, 0.017))
        regenerated = centers(late[1], 5210, 5292)
        print("Analytic refit for CHEOPS", late[1][3], regenerated)
        print(
            "Original CHEOPS speed forecasts (03,05,04)", CHEOPS_SPEED[int(rate == 0)]
        )
        assert abs(late[1][3] - (10.586 if rate is None else 0)) < 0.005
        np.testing.assert_allclose(
            abs(regenerated[[1, 3, 4], 2]),
            CHEOPS_SPEED[int(rate == 0)],
            atol=0.00025,
            rtol=0,
        )
        # Independent finite-difference check of the analytic transverse speed.
        from motion import state

        t = regenerated[:, 0]
        v = (state(t + 0.0001, late[1])[0] - state(t - 0.0001, late[1])[0]) / 0.0002
        np.testing.assert_allclose(v, regenerated[:, 2], atol=2e-8, rtol=0)
    ev, _ = events(d, p)
    print("C2 ordinary eclipses", timings(d["ch2DEFAULT"])[:, 1:4])
    print("Inferred events and speeds", np.c_[ev, abs(ev[:, 1]) * KMS].round(5))
    assert (ev[5:7, 1] > -0.19).all() and (ev[[1, 3], 1] < -0.22).all()
    assert np.array_equal(cycles(ev[:, 0]), [-1, 0, 1, 2, 3, 186, 188, 189, 229])
    assert np.allclose(
        ev[:, 0],
        [
            2069.601,
            2090.067,
            2103.422,
            2123.965,
            2137.285,
            5240.932,
            5274.790,
            5287.171,
            5965.101,
        ],
        atol=0.025,
        rtol=0,
    )
    assert np.allclose(
        ev[:, 1],
        [0.158, -0.234, 0.156, -0.232, 0.158, -0.175, -0.169, 0.223, 0.227],
        atol=0.01,
        rtol=0,
    )
    print("Gap 2014 and 2023", ev[2, 0] - ev[1, 0], ev[7, 0] - ev[6, 0])
    for rate in [None, 0.0]:
        c, q, er = fit(rv, sky, rate, k2=False, events=ev)
        print("joint", round(c, 3), q.round(6), er.round(6))
        assert abs(c - (33.33 if rate is None else 294.05)) < 1.5
        if rate is None:
            par = scans(sky, q, 0.08)[1]
            print("Parallax and axis", par[4], np.linalg.norm(par[5:]))
            print(
                "turn and anomalistic period",
                q[3] * (ev[-1, 0] - T0) / Y,
                q[0] / (1 - q[0] * q[3] / 360 / Y),
            )
            assert (
                abs(q[3] - 9.62) < 0.23
                and abs(q[0] - 33.8692) < 0.002
                and abs(q[2] - 0.254) < 0.01
            )
            print(
                "no CHEOPS 04/05",
                fit(rv, sky, k2=False, events=np.delete(ev, [6, 7], 0))[1][3],
            )
            print("joint with AGIS", fit(rv, sk, k2=False, events=ev)[1][3])
    for kw in [{}, {"drift": True}, {"use_speed": False}]:
        for rate in [None, 0]:
            c, q = alternative(ev, rate=rate, **kw)
            print("eclipses", kw, rate, c, q)
            assert (rate is None and c < 5) or (rate == 0 and c > 140)
    clock(k, p)
    blocks(rv, sky, ev)
    if full:
        for rate in [None, 0]:
            _, q, cov = fit(rv, sky, rate, cov=True)
            if rate == 0:
                cov = np.insert(np.insert(cov, 3, 0, 0), 3, 0, 1)
            forecast(q, cov)
        for angle in (0, np.pi / 3, np.pi / 2):
            simple, rate = three(angle=angle)
            print("gravity", angle, simple, rate)
            assert 9.7 < rate < 10.3
        sims(rv, sky)
        imp = implants(k)
        for speed in [0.152, 0.228]:
            b = imp[imp[:, 1] == speed, 2:]
            print(
                "injections",
                speed,
                len(b),
                np.sqrt((b**2).mean(0)),
                np.max(abs(b), axis=0),
            )
            assert len(b) == 22 and np.std(b[:, 1]) < 0.017
        rivals(ev)
        blends(rv, sky, p)
        stress(d, p, p0)
    print(
        "PASS • HD 144548 • turning ellipse favored in development and at the reserved eclipse"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true")
    main(parser.parse_args().full)
