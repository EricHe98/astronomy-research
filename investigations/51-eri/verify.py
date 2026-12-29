"""Offline replay including calibration, all peaks and later diagnostic tests."""

import sys

import numpy as np
from numpy.testing import assert_allclose as near

from analysis import forecasts, hold, pre, read, scramble
from constraints import boundary, eccentric_example, multi, score
from imaging import baseline, compare, imaging, slopes
from power import (
    MODE,
    P,
    benchmark,
    comparison,
    coplanar,
    curve,
    empirical,
    mass,
    peaks,
    scenarios,
    simulate_geometry,
    summarize,
    tilt,
)
from search import (
    Search,
    alpha,
    design,
    groups,
    orient,
    outer,
    partial,
    plate,
    size,
    weights,
)
from waves import (
    F,
    distortion,
    doppler,
    field,
    forecast_null,
    terms,
    tess,
    velocity,
    wave,
)


def unit(a):
    near(alpha(P, 20), 0.33641262, atol=1.0e-7)
    near(mass(P, alpha(P, np.array([1, 5, 20, 50]))), [1, 5, 20, 50])
    for ci in [-1, -0.3, 0, 0.5, 1]:
        b = orient(0.7, ci, 1.23)
        near(size(b), 1)
        near(boundary(b, np.eye(4) * 0.25, 1.5), 1, atol=1.0e-7)
        assert boundary(b, np.eye(4), 0.8) == 0
    # Circular phase simply rotates the two basis vectors.
    near(design(a, 250, 0, 0.25)[:, :2], -design(a, 250)[:, 2:], atol=1.0e-10)
    near(plate(a).shape, [97, 5])
    assert (a[:, 13] == 0).all() and (a[:, 14] == 4).all() and (a[:, 16] == 0).all()
    assert a[:, 9].sum() == 861 and len(np.unique(groups(a))) == 35
    assert len(np.load("design.npz")["missing"]) == 6


def field_checks(a, d):
    benchmark()
    tab = comparison(verbose=True)
    assert len(tab) == 47 and sum(tab[:, 4] >= 40) == 17 and tab[:, 9].sum() == 0
    low = tab[tab[:, 3] < 0.33]
    assert len(low) == 32 and sum(low[:, 4] >= 40) == 2
    near([tab[:, 8].sum(), low[:, 8].sum()], [892, 873])
    sim = simulate_geometry()
    assert sim[0, 1] == 12
    near(sim[1:5, 0], [49, 235, 235, 186])
    recovery = empirical(a)
    print("day-residual injections P, M, e, same-plane, triggered, recovered of 256")
    print(recovery.round(3))
    near(recovery[:, 5].reshape(-1, 5)[[2, 6]], [[242, 241, 216, 254, 115], [256] * 5])
    stars = np.load("stars.npz")
    assert np.array_equal(stars["roster"][2:], d["hg_names"][1:])
    l = []
    # Target uses the extra digits available in Balmer Table 3.
    pm = slopes(a)
    delta = pm - [44.2575, -64.1774]
    near(delta, [-0.06785, -0.07461], atol=0.0001)
    print("slope and difference from HG", pm, delta)
    for m in [0.0, 4.0, 6.8, 12.0]:
        v, long = baseline(a, m)
        print(
            "outer mass, expected difference, residual", m, v - long, delta - v + long
        )
    err = weights(a, 0.1)
    q = np.linalg.qr(plate(a) / err[:, None])[0]
    z = partial(outer(a, 1)[0] / err, q)
    print(
        "b linearized MJ",
        z @ partial(a[:, 7] / err, q) / (z @ z),
        1 / np.linalg.norm(z),
    )
    for row in tab:
        i = int(row[0])
        if np.isfinite(d["hg"][i + 1]).all():
            l.append([row[3], *(slopes(stars[f"a{i + 2}"]) - d["hg"][i + 1, :2])])
    l = np.array(l)
    for vals, n, nabove in [(l, 43, 16), (l[l[:, 0] < 0.33], 31, 4)]:
        radii = np.linalg.norm(vals[:, 1:], axis=1)
        print(
            "HGCA",
            n,
            "median",
            np.median(radii),
            "above",
            sum(radii >= np.linalg.norm(delta)),
        )
        assert len(vals) == n and sum(radii >= np.linalg.norm(delta)) == nabove


def detector_check(a, d):
    """Retrospective. Same photons, alternate weighting and colour nuisance."""
    tab = d["af"]
    raw = tab[tab[:, 6] == 1]
    assert (len(tab), len(raw)) == (861, 829)
    b = a[raw[:, 0].astype(int)].copy()
    assert np.max(np.abs(raw[:, 1] - b[:, 0])) < 40 / 86400
    b[:, 0] = raw[:, 1]
    theta = np.deg2rad(raw[:, 2])
    b[:, 4:6] = np.c_[np.cos(theta), np.sin(theta)]
    b[:, 7:9] = raw[:, 3:5]
    y = b[:, 7] - outer(b)[0]
    trial = (P, 0, 0)
    fit = Search(b, float(d["agis_noise"]), grid=np.array([trial]), nuisance=raw[:, 5])
    r = fit.fit(y, trial)
    print("AGIS AF + colour nuisance, 219.15 d, mas and gain", r["amp"], r["gain"])
    near([r["amp"], r["gain"]], [.06606, 4.463], atol=.002)
    near([d["gaia_source"][6], d["nss_two_body_orbit"][7]], [71.311, 7.347], atol=.001)


def short(d):
    assert len(np.unique(d["rv_id"])) == 53 and (d["rv"][:, 3] == 0).sum() == 48
    primary, match, n = velocity(d)
    near(primary[:4], [0.80553, 0.14432, 0.08563, 0.02414], atol=0.0001)
    assert n == 1 and np.argmax(match) == 0
    t, v = d["rv"][d["rv"][:, 3] == 0, :2].T
    print("first harmonic", wave(t, v, 2 * F, x=np.c_[np.ones(len(t)), terms(t)])[:4])
    rows, early, after, sols = tess(d)
    near(forecast_null(rows, early), [[52, 0, 18, 0, 11, 7], [26, 0, 9, 12, 6, 307]])
    near([r[3].sum() for r in rows], [17253, 17214, 25973, 15856])
    near(after[:, 0], [0.6712, 0.7942], atol=0.0001)
    near(sols[0, 1], 0.5397356, atol=1.0e-7)
    print("at local TESS period, redshift and optical phases")
    f = sols[0, 1]
    print(wave(t, v, f)[:4])
    for t, y, x, n, *_ in rows:
        print(wave(t, y, f, x=x, blocks=np.floor(t), err=1 / np.sqrt(n))[:4])
    field(d)
    assert distortion(d) == 1829


def predictions(a, rv):
    p = np.loadtxt("predictions.csv", delimiter=",", skiprows=1)
    near(forecasts(read()), p, rtol=0.0005, atol=0.0001)
    h = np.array([hold(read(False), v) for v in p])
    print("held-out costs and signed scales", h)
    near(h[:, 2], [-10.306, -16.809], atol=0.001)
    print("SPHERE+GRAVITY early circle", compare(p[0]))
    near(compare(p[0])[[0, -1]], [[10.351, 14.164], [3.585, 2.777]], atol=0.001)
    z, top, focus = pre(a)
    near(z, 30, atol=0.01)
    near([focus["amp"], focus["cap"]], [0.12426, 0.3230], atol=0.0001)
    assert sum(scramble(a) >= z - 1.0e-8) == 133
    y = a[:, 7] - outer(a)[0]
    s = Search(a)
    for kind, rows in [
        (
            "eccentric",
            [np.r_[v["gain"], v["amp"], v["orbit"], v["coef"]] for v in s.refine(y)],
        ),
        ("circular", peaks(a)),
    ]:
        for gain, amp, p, e, ph, *b in rows:
            dv = doppler(rv, p, e, ph, np.array(b))
            c = compare(np.r_[p, e, ph, b])
            print(
                kind,
                "gain, axis, period",
                np.round([gain, amp, p], 4),
                "RV K,costs",
                dv.round(3),
                "image costs",
                c[:, 1].round(3),
            )
    near(doppler(rv, *top["orbit"], top["coef"])[0], 3.93, atol=0.02)
    print("all-scan circle on imaging", compare(np.r_[P, 0.0, 0.0, focus["coef"]]))
    # Coplanar imaging-only score range over phase.
    from power import linked

    angles = np.arange(4096) * 2 * np.pi / 4096
    for per in [P, MODE[1]]:
        w = 1 / weights(a, 0.1)
        q = np.linalg.qr(plate(a) * w[:, None])[0]
        r = partial(y * w, q)
        for sense in [-1, 1]:
            beta = (
                alpha(per, 20)
                * linked(sense)
                @ np.array([np.cos(angles), np.sin(angles)])
            )
            z = partial(design(a, per) * w[:, None], q) @ beta
            change = np.min(np.sum((r[:, None] - z) ** 2, axis=0)) - r @ r
            print("plane, sense, minimum extra cost", per, sense, change)
            if per == P:
                near(change, 92.28 if sense == 1 else 82.32, atol=0.01)
        for method in ["linear", "quadratic", "orbit"]:
            y2, k = imaging(per, method=method)
            costs = np.sum((y2[:, None] - k @ beta) ** 2, axis=0)
            print(
                "image phase range",
                per,
                method,
                y2 @ y2,
                costs.min(),
                costs.max(),
                np.median(np.sum((k @ beta) ** 2, axis=0)),
            )
    # Balmer's 0.6 yr is an illustration. Scan nearby circular periods.
    for p in [P, *MODE, 212., 215., 218., 220., 222., 225., 227., 230., 231.5, 257.5, 365.25]:
        r = multi(a, y, rv, p)
        chi = np.diag(np.cumsum(r[:, :3], axis=1))
        print("20 MJ, sequential change from null", p, chi)
        if p == P:
            near(chi, [14.081, 19.961, 25.166], atol=0.01)
        if p == 225.:
            near(chi[-1], 3.52, atol=.01)
        if p != 365.25:
            near(chi[0], score(a, y, p, 20)[-1], atol=0.001)
    for name, u, v, f, h in scenarios(a):
        c = multi(u, v, rv, P, floor=f, extra=h)
        print(name, "combined", np.diag(np.cumsum(c[:, :3], axis=1)))
    near(multi(a, y, rv, P, ecc=.8)[-1, :3].sum(), -6.823, atol=.01)
    for opts in [
        {"ecc": 0.1},
        {"ecc": 0.35},
        {"ecc": 0.65},
        {"ecc": 0.85},
        {"rvfloor": 0.7},
        {"method": "quadratic"},
        {"imgfloor": 0.25},
    ]:
        c = multi(a, y, rv, P, **opts)
        print(opts, "combined", np.diag(np.cumsum(c[:, :3], axis=1)))
        if "ecc" in opts:
            e = opts["ecc"]
            check = eccentric_example(a, y, rv, P, e, c[-1])
            coplane = multi(a, y, rv, P, ecc=e, plane_grid=True)
            print("coplanar minimum on grid", coplane)
            expected = {
                .10: [23.73, 24.44, 91.72],
                .35: [16.84, 18.72, 74.76],
                .65: [1.73, 5.24, 36.73],
                .85: [-9.10, -6.04, 5.35],
            }
            near([*check[:2], coplane], expected[e], atol=.025)
            if e == .85:
                near(check[2:6], [3.734, 1.336, 9.041, 45.675], atol=.002)
                near(check[6:], [.03523, -.00151], atol=1e-4)


def limits(a):
    out = summarize(curve(a))
    if "--export" in sys.argv:
        np.savetxt(
            "limits.csv",
            out,
            header="period_days,n_variants,free_mas,b_plane_mas,reverse_mas,max_free_mas,max_b_plane_mas,max_reverse_mas",
            comments="",
            delimiter=",",
            fmt="%.10g",
        )
    near(np.loadtxt("limits.csv", delimiter=",", skiprows=1), out, atol=1.0e-7)
    semi = out[np.abs(out[:, 0] - 183).argmin()]
    near(mass(semi[0], semi[5]), 79.83, atol=.02)
    tt = tilt(a)
    near(tt[:, 2].min(), 42.597, atol=0.002)
    print("minor axis, free cap, minimum tilt from face-on", tt.round(4))
    for p in [P, *MODE]:
        r = out[np.isclose(out[:, 0], p)][0]
        print(p, "nominal + variant mass caps", mass(p, r[2:]).round(4))
        print("coplanar corrected max MJ and response")
        for e in [0.0, 0.10, 0.20, 0.35, 0.65]:
            cap, resp = coplanar(a, e, p)
            print(e, cap, resp)
            if e == 0.10 and p == P:
                near(cap, 12.7724, atol=0.001)
    sub = out[out[:, 0] >= 450]
    assert len(sub) == 139
    near(np.max(mass(sub[:, 0], sub[:, 5])), 12.863, atol=0.002)


if __name__ == "__main__":
    a = np.vstack([read(), read(False)])
    d = np.load("checks.npz", allow_pickle=False)
    unit(a)
    detector_check(a, d)
    short(d)
    field_checks(a, d)
    predictions(a, d["rv"])
    limits(a)
    print(
        "PASS · 51 Eridani | 97 astrometric rows, 53 spectra, four TESS sectors, 48 comparison stars"
    )
