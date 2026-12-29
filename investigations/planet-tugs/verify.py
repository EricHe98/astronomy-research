"""Offline numerical replay. --stress also refits the costly deletion and calibration checks."""

import argparse
import hashlib, gzip
from calibrate import calibration
from forecast import contrast, from_images
from velocity import nights, rvtest, nss, nss_rv, vr, rivals, joint_singles
from dynamics import orbit_fit, star, integrate, long_motion, HG_PM, elements, initial
import numpy as np
import pandas as pd
from orbit import (
    CUT,
    H23,
    HOST,
    K26,
    ROOT,
    YR,
    accel,
    assess,
    designs,
    fit,
    load,
    plate,
    remove,
    rss,
    scale,
    tracks,
    visits,
)


def field_test(controls, motion):
    out = []
    for key, d in controls.groupby("source_id"):
        if key not in motion.index:
            continue
        d = visits(d)
        x = plate(d)
        y = d.al.to_numpy()
        beta = fit(x, y)
        r = motion.loc[key]
        out.append(
            [
                scale(remove(x, y)),
                beta[2] - r.pmRAhg,
                beta[3] - r.pmDEhg,
                r.e_pmRAhg,
                r.e_pmDEhg,
            ]
        )
    a = np.asarray(out)
    return a


def gaia(d, floor, tests):
    x = plate(d)
    y = d.al.to_numpy()
    b, c = designs(d).T
    alt = nss(d)
    G, k, *_ = assess(d, y, floor)
    field = tests["B only"][:, 0]
    print("fixed c vs profiled B", G, k, "controls at least as high", sum(field >= G))
    assert (
        abs(G - 379.997) < 0.01
        and abs(k - 0.89) < 0.001
        and sum(field >= G) == 2
        and G > np.percentile(field, 95)
    )
    assert np.allclose(fit(np.c_[x, b, c], y)[-2:], [1.17057, 0.89002], atol=0.0001)
    for name, bc in [
        ("Kral", designs(d)),
        ("Hinkley", designs(d, H23)),
        ("Gaia alternative", np.c_[alt * 0, alt]),
    ]:
        late, cost = contrast(d, y, bc, floor)
        print(
            name,
            "late RMS and full costs [none, B, c, both]",
            late.round(4),
            cost.round(2),
        )
        goal = {"Kral": 0.13443, "Hinkley": 0.4105, "Gaia alternative": 0.14174}[name]
        assert abs(late[-1] - goal) < 0.0002
        if name == "Kral":
            assert np.allclose(late[:3], [1.2485, 0.9928, 0.3846], atol=0.0002)
            assert abs(cost[-1] - 25.99) < 0.02
    assert abs(rss(remove(x, y - alt)) / floor**2 - 24.334) < 0.002
    print(
        "Gaia alternative vs pair, residual RMS mas",
        np.sqrt(np.mean(remove(x, b + c - alt) ** 2)),
    )
    months = np.floor((d.mjd - 56658.0) / (0.5 * YR)).astype(int)
    C = []
    H = []
    for i in np.unique(months):
        j = months != i
        C.append(assess(d[j], y[j], floor)[1])
        H.append(
            [contrast(d[j], y[j], designs(d[j], m), floor)[0][-1] for m in (K26, H23)]
        )
    print("semester c scales", np.round(C, 3), "forecast RMS K/H", np.round(H, 3))
    assert min(C) > 0.85 and max(C) < 0.93 and all(k < h for k, h in H)
    t = (d.mjd.to_numpy() - CUT) / YR
    a = accel(d)
    for name, z in [
        ("B", b),
        ("acceleration", a),
        ("jerk", np.c_[a, a * t[:, None]]),
        ("colour", np.c_[b, d.color]),
        (
            "scan",
            np.c_[b, np.cos(3 * np.deg2rad(d.angle)), np.sin(3 * np.deg2rad(d.angle))],
        ),
    ]:
        r, h = remove(np.c_[x, z], np.c_[y, c]).T
        print(
            name, "fixed gain, scale", (2 * r @ h - h @ h) / floor**2, r @ h / (h @ h)
        )
    for name, v in [
        ("error", floor / np.maximum(d.err.to_numpy(), 0.05)),
        (
            "daily",
            1 / np.sqrt(d.groupby(np.floor(d.mjd)).al.transform("size").to_numpy()),
        ),
    ]:
        amps = fit(np.c_[x, b, c] * v[:, None], y * v)
        print(name, "B/c", amps[-2:])
    ag = d[d.agis >= 3].copy()
    ag["al"] = ag.agis_al
    print("AGIS only", len(ag), assess(ag, ag.al.to_numpy(), floor))
    assert len(ag) == 56
    return ag


def finite_check():
    p = initial()
    t = np.array([56956.0, 59000.0, 60834.0])

    def both(q):
        w = integrate(q, t)
        return np.concatenate((w, star(q, w)), axis=1)

    z = both(p)
    for i in range(15):
        h = np.eye(16)[i] * 1.0e-6
        grad = (both(p + h)[:, :, 0] - both(p - h)[:, :, 0]) / 2.0e-6
        assert np.max(abs(grad - z[:, :, i + 1])) < 2.0e-5
    assert np.allclose(z[1, 12:14, 0] * p[15], sum(tracks([59000.0])))
    assert (
        np.max(abs(integrate(p, t)[:, :, 0] - integrate(p, t, rtol=1.0e-12)[:, :, 0]))
        < 1.0e-7
    )


def local(r):
    return np.sqrt(np.diag(np.linalg.inv(r.jac.T @ r.jac)))


def planning(p, rv):
    # Positive = redder. Conditional on one fitted two-companion orbit.
    t = np.r_[rv.loc[rv.mjd > 59580, "mjd"].values, 61632.0]
    w = integrate(p, t)
    v = star(p, w)[:, 5] * 4740.47
    middle = np.argsort(v[:-1, 0])[3:5]
    return np.r_[v[-1] - v[middle].mean(axis=0), 0.0]


def soln(label, p, r, rv):
    delta = planning(p, rv)
    s = np.sqrt(delta[1:] @ np.linalg.inv(r.jac.T @ r.jac) @ delta[1:])
    print(
        label,
        "cost",
        round(rss(r.fun), 3),
        "star/B/c/parallax",
        p[12:].round(4),
        "local",
        local(r)[12:].round(4),
    )
    print(
        "B, c (au, e, deg, years)",
        [a.round(4) for a in elements(p)],
        "2027",
        round(delta[0], 1),
        round(s, 1),
    )


def controls_check():
    q = load("controls")
    assert len(q) == 5500 and q.source_id.nunique() == 65
    floor, tests = calibration(q)
    assert floor == 0.1 and len(tests["B only"]) == 64
    cut = np.percentile(tests["B only"][:, 0], 95)
    for kind, num in zip(
        ["native", "B only", "half c", "B+c", "older orbit"], [3, 3, 5, 55, 57]
    ):
        g, k, w, m = tests[kind].T
        assert sum((g > cut) & (w > 0) & (m > 0)) == num
    base = pd.read_csv(ROOT / "baseline.csv", dtype={"source_id": str}).set_index(
        "source_id"
    )
    a = field_test(q, base)
    center = np.median(a[:, 1:3], axis=0)
    print(len(a), "long-motion controls", center, [scale(c) for c in a[:, 1:3].T])
    assert len(a) == 62 and np.allclose(center, [0.026, 0.05], atol=0.001)
    return floor, tests, center


def spectroscopy(d, p):
    h = pd.read_csv(ROOT / "harps.csv")
    assert len(h) == 154 and h["product"].nunique() == h.sha256.nunique() == 154
    print(
        "shift injection",
        h.injected_ms.min(),
        h.injected_ms.median(),
        h.injected_ms.max(),
    )
    assert abs(h.injected_ms.median() - 200.0) < 0.1
    for col, sun, skip in [
        ("all", 90, False),
        ("blue", 90, False),
        ("red", 90, False),
        ("all", -8, False),
        ("all", -12, False),
        ("all", 90, True),
    ]:
        n = nights(h, col, sun, skip)
        _, scores = rvtest(n, p)
        print(col, sun, skip, len(n), "later", scores.late.round(2).to_dict())
        assert scores.late["Kral"] < scores.late["B only"] < scores.late["constant"]
    n = nights(h)
    a, scores = rvtest(n, p)
    berv_test(h, n, a)
    print("RV RMS in m/s", scores.round(2))
    assert np.allclose(
        scores.late.loc[["Kral", "B only", "constant", "Gaia +"]],
        [30.81, 85.80, 136.76, 37.3],
        atol=0.08,
    )
    assert (len(n), sum(n.mjd >= 58849), sum(n.mjd > 59580)) == (44, 11, 8)
    print(
        "May 2018 to Oct 2022",
        n[n.mjd > 59580].speed.median() - n.speed.loc[58249],
        (a[n.mjd > 59580].median() - a.loc[58249]).round(1).to_dict(),
    )
    v = n.mjd.to_numpy()
    print("model differences rms m/s", np.std(vr(v, K26).sum(axis=1) - nss_rv(v)))
    t = np.r_[v[-8:], 61632.0]
    for name, val in [
        ("Gaia +", nss_rv(t)),
        ("Kral", vr(t, K26).sum(axis=1)),
        ("Hinkley", vr(t, H23).sum(axis=1)),
    ]:
        print(name, "change 2027 vs 2022", round(val[-1] - np.median(val[:-1]), 1))
    a = rivals(d, n)
    print(
        "free single [P, rms, e, tau, axis, imitation rms, late RV rms, 2027 change, training chi]",
        a.round(5),
    )
    assert a[:, 1].max() < 0.058 and 0.006 < a[5, 5] < 0.007 and 0.003 < a[3, 5] < 0.004
    n["error"] = np.maximum(n.scatter, 43.0)
    return n


def single_check(d, n, long, model, r):
    # Host data only. The simultaneous fit also paid the cost for the resolved images
    # and stellar mass. Subtract those terms, not any of the host constraints.
    cost = rss(r.fun[34:]) - ((model[12] - 1.29) / 0.1) ** 2
    joint = joint_singles(d, n, long)
    print("host cost in joint fit", cost)
    print(
        "joint host-only singles [P, cost, Gaia, HG, HARPS, e, axis, 2027 change]",
        joint.round(3),
    )
    assert abs(cost - 69.668) < 0.02
    assert np.allclose(joint[[3, 5, 7], 1], [75.45, 71.29, 69.75], atol=0.025)
    assert np.allclose(joint[[3, 5, 7], -1], [-169, -46.66, -5.29], atol=0.15)


def observing(p, r):
    # Angular offsets of c (east, north) and B's relative Keck velocities.
    pos = integrate(p, [61632.0])[0, 3:5]
    dx = np.c_[p[15] * pos[:, 1:], pos[:, 0]]
    cov = dx @ np.linalg.inv(r.jac.T @ r.jac) @ dx.T
    print(
        "2027 c offset, local scale",
        np.round(p[15] * pos[:, 0], 3),
        np.sqrt(np.diag(cov)).round(3),
    )
    print(
        "2020, 2022 Keck B-star km/s",
        np.round(4.74047 * integrate(p, [59121.0, 59780.0])[:, 8, 0], 3),
    )


def berv_test(h, n, a):
    # The April/May spectra are mostly on the opposite side of Earth's orbit
    # from the September/October test nights. Fit an extra seasonal nuisance.
    x = np.c_[
        np.ones(len(n)), h.groupby(np.floor(h.mjd + 0.3)).berv.median().loc[n.index]
    ]
    j = n.mjd.to_numpy() < 58849
    err = np.maximum(43.0, n.scatter.to_numpy())
    rms = []
    for model in ("Kral", "B only", "constant", "Gaia +"):
        r = n.speed.to_numpy() - a[model].to_numpy()
        co = fit(x[j] / err[j, None], r[j] / err[j])
        rms.append(np.sqrt(np.mean((r - x @ co)[~j] ** 2)))
    print("with barycentric trend (pair, B, flat, alternative)", np.round(rms, 2))
    assert np.allclose(rms, [34.63, 52.37, 87.25, 50.11], atol=0.02)


def main(stress=False):
    for name, code in DIGESTS.items():
        data = (ROOT / name).read_bytes()
        if name.endswith(".gz"):
            data = gzip.decompress(data)
        assert hashlib.sha256(data.replace(b"\r\n", b"\n")).hexdigest() == code, name
    finite_check()
    floor, tests, center = controls_check()
    raw = load("star")
    d = visits(raw)
    assert (
        len(raw) == 96
        and len(d) == 66
        and (d.mjd < CUT).sum() == 36
        and set(d.source_id) == {HOST}
    )
    assert (
        d.blend.sum() == 0 and set(d.gate) == {4} and max(abs(d.all_al - d.al)) < 0.001
    )
    ag = gaia(d, floor, tests)
    for model, drop in [(K26, False), (K26, True), (H23, False)]:
        bc, start, img = from_images(d, model, drop)
        print(
            "images",
            model[2:4],
            drop,
            rss(img.fun),
            contrast(d, d.al.to_numpy(), bc, floor)[0].round(4),
        )
        if model == K26:
            assert abs(contrast(d, d.al.to_numpy(), bc, floor)[0][-1] - 0.14) < 0.01
    p, r = orbit_fit(d)
    assert np.allclose(p[12:], [1.25661, 23.9745, 9.3998, 24.58537], atol=0.001)
    assert abs(rss(r.fun) - 58.5301) < 0.001
    n = spectroscopy(d, p)
    soln("sky", p, r, n)
    assert abs(planning(p, n)[0] - 149.8) < 0.1
    print("sky predicted long baseline vs observed", long_motion(p, d), HG_PM)
    long = (HG_PM + center, 0.08)
    both, s = orbit_fit(d, start=p, rv=n, baseline=long)
    soln("with HG and RV", both, s, n)
    assert abs(both[14] - 10.99) < 0.04 and abs(planning(both, n)[0] - 130.6) < 0.2
    single_check(d, n, long, both, s)
    observing(p, r)
    observing(both, s)
    if stress:
        sensitivity(d, p, n, ag, long, both)
    print(
        "HD 206893 offline replay passed"
        + (" with full sensitivity checks" if stress else "")
    )


def single_deletions(d, n, long):
    from velocity import ALT

    yrs = np.floor((d.mjd - 56658.0) / YR)
    rvyrs = np.floor((n.mjd - 51544.0) / YR)
    forecasts = []
    for scans, nights1 in [(d[yrs != y], n) for y in np.unique(yrs)] + [
        (d, n[rvyrs != y]) for y in np.unique(rvyrs)
    ]:
        forecasts.append(
            joint_singles(scans, nights1, long, periods=[ALT[-1], 30.5], reference=n)[
                :, -1
            ]
        )
    print("14.4 and 30.5 year single forecasts by deletion", np.round(forecasts, 2))
    assert np.allclose(
        np.percentile(forecasts, [0, 100], axis=0),
        [[-61.15, -12.76], [-29.37, 5.39]],
        atol=0.15,
    )


def sensitivity(d, p, n, ag, long, both):
    sky_deletions, joint_deletions = [], []

    def refit(label, scans=d, start=p, **kwargs):
        a, r = orbit_fit(scans, start=start, **kwargs)
        pos = a[15] * integrate(a, [61632.0])[0, 3:5, 0]
        if str(label).startswith("all omit"):
            joint_deletions.append([a[14], planning(a, n)[0], *pos])
        if str(label).startswith("omit GRAVITY"):
            sky_deletions.append(a[14])
        print(
            label,
            round(rss(r.fun), 3),
            a[12:].round(3),
            round(planning(a, n)[0], 2),
            pos.round(2),
            flush=True,
        )
        return a

    single_deletions(d, n, long)
    for kw in [
        dict(drop=True),
        dict(extra=0.1),
        dict(extra=0.025),
        dict(system=0.1),
        dict(system=0.2),
        dict(err=0.065),
        dict(err=0.15),
        dict(starmass=1.4),
        dict(starmass=1.19),
        dict(colour=True),
        dict(fixed={14: 13.0}),
        dict(fixed={14: 12.7}),
        dict(fixed={14: 11.1}),
    ]:
        refit(kw, **kw)
    for k in [[2, 8], [5, 11]]:
        v = p.copy()
        v[k] *= -1
        refit("reflected " + str(k), start=v)
    refit("AGIS", ag)
    other = refit("H23 seed", start=initial(H23))
    assert abs(other[14] - p[14]) < 0.005
    for year in [2019, 2021, 2022, 2023, 2024, 2025]:
        refit("omit GRAVITY " + str(year), exclude=year)
    blocks = np.floor((d.mjd - 56658.0) / (0.5 * YR)).astype(int)
    for j in np.unique(blocks):
        refit("omit Gaia " + str(j), d[blocks != j])
    refit("with RV", rv=n)
    refit("with HG", baseline=long)
    dark = nights(pd.read_csv(ROOT / "harps.csv"), sun=-18)
    dark["error"] = np.maximum(43.0, dark.scatter)
    by_season = n.copy()
    counts = n.groupby(np.floor((n.mjd - 51544.0) / YR + 2000)).mjd.transform("size")
    by_season["error"] *= np.sqrt(counts)
    refit("all equal HARPS years", start=both, rv=by_season, baseline=long)
    refit("no HG, equal HARPS years", start=p, rv=by_season)
    refit("all, astronomical darkness", start=both, rv=dark, baseline=long)
    refit("all, double HG error", start=both, rv=n, baseline=(long[0], 0.16))
    refit("all without field offset", start=both, rv=n, baseline=(HG_PM, 0.10))
    refit("all with season errors", start=both, rv=n, baseline=long, system=0.1)
    refit("all with 13 Jupiter", start=both, rv=n, baseline=long, fixed={14: 13.0})
    for year in [2019, 2021, 2022, 2023, 2024, 2025]:
        refit(
            "all omit GRAVITY " + str(year),
            start=both,
            rv=n,
            baseline=long,
            exclude=year,
        )
    for year in [2016, 2017, 2018, 2019, 2021, 2022]:
        refit(
            "all omit RV " + str(year),
            start=both,
            rv=n[np.floor((n.mjd - 51544.0) / YR + 2000) != year],
            baseline=long,
        )
    for period in [1, 2, 3, 4, 5, 6]:
        refit(
            "all omit Gaia year " + str(period),
            d[(blocks + 1) // 2 != period],
            start=both,
            rv=n,
            baseline=long,
        )

    assert len(sky_deletions) == 6 and len(joint_deletions) == 18
    assert np.allclose(
        np.percentile(sky_deletions, [0, 100]), [7.177, 10.92], atol=0.01
    )
    assert np.allclose(
        np.percentile(joint_deletions, [0, 100], axis=0),
        [[10.364, 119.60, -95.18, -80.12], [11.439, 147.83, -88.48, -64.78]],
        atol=0.08,
    )


DIGESTS = {
    "controls.csv.gz": "f569d64cd0fe7dbf2855ef5dde455bc3f9242c11786c6693e4dddcfba9e0c39d",
    "star.csv.gz": "73791f00d01e77caa99e16764e44416b0537b7091c73aac5f75f5a82de79db06",
    "harps.csv": "ec2e3910f1e4e69164f89b64ee0943423afddb43ef342071484e872baaccae35",
    "gravity.csv": "15f799cc8841088e2274a65cfe0d5e8dfd6da39fb1d42b3c9aa23d3d561d1bdf",
    "baseline.csv": "1a8b508fcb2eaef190794bc5e54cfaeaf081b85c2d4ad0940b7d01b270b57d5e",
}

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--stress", action="store_true")
    main(parser.parse_args().stress)
