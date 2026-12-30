"""Offline checks from compact visit, spectral and imaging products."""

import numpy as np
import pandas as pd
from calibrate import ROOT, read, noise, phi, plate, xy, REF
from split import FROZEN
from orbit import Fit, HST, en, relative
from tilt import profile as physical


def data(mode="al"):
    import hubble

    s = hubble.measure(np.load(ROOT / "reserve.npz"), ["2001"])
    assert len(s) == 8 and s.ok.all()
    a = s[s.exp > 100][["east", "north"]].median().values
    b = s[s.exp < 100][["east", "north"]].median().values
    h = np.insert(
        HST,
        1,
        [s.mjd.mean(), np.linalg.norm(a), np.degrees(np.arctan2(*a)) % 360, 15.0, 15.0],
        axis=0,
    )
    d = pd.concat([read("early", mode), read("late", mode)], ignore_index=True)
    return d, h, a, b


def sky():
    import calibrate, recovery, velocity, forecast, hubble, json

    for sid, a in read("standards").groupby("source_id"):
        r = calibrate.scan(a)[0]
        print("benchmark", sid, len(a), r.round(3))
        assert abs(r[1] / (509.6 if sid.startswith("12") else 2070.47) - 1) < 0.01
    velocity.check()
    ref = calibrate.field()
    assert (len(ref), sum(ref.null > 9), sum(ref.full > 9), sum(ref.half > 9)) == (
        64,
        0,
        58,
        26,
    )
    tests = recovery.trial()
    assert sum(tests[:, -1] < 0.5) == 30
    with np.load(ROOT / "reference.npz") as images:
        m = hubble.measure(images, ["1999", "Jan03", "Dec03", "2012"])
        j = hubble.recovery(images, ["Jan03", "Dec03"])
    r = np.linalg.norm(j[:, 2:4], axis=1)
    print("reference HST", len(m), len(j), sum(r < 10), np.percentile(r, 95))
    assert (len(m), len(j), sum(r < 10)) == (20, 96, 76)
    d, h, a, b = data()
    assert len(d) == 44 and np.linalg.norm(a - b) < 45
    lock = json.loads((ROOT / "prediction.json").read_text())
    pred = lock["orbit"]["free"]["GO9072"]
    delta = np.linalg.norm(a - pred)
    print("2001 long and short", a, b, "forecast miss", delta)
    assert delta < 15 and abs(delta - 8.9) < 0.1
    late = read("late")
    chi = {
        k: float(np.sum(((late.al.values - z) / noise(late)) ** 2))
        for k, z in forecast.apply(late, lock).items()
    }
    print("later costs", {k: round(v, 2) for k, v in chi.items()})
    np.testing.assert_allclose(
        [chi[k] for k in ("linear", "free", "published_shape", "acceleration")],
        [23747.29, 73.41, 7.58, 5406.83],
        atol=0.03,
    )
    ctrl = forecast.controls(lock)
    assert len(ctrl) == 64 and chi["linear"] - chi["free"] > max(9, ctrl.max())
    print("field max", ctrl.max())
    # Refit the early orbit and compare with the locked arrays, allowing
    # equivalent shifts of the periastron epoch by an integer number of cycles.
    free = Fit(read("early")).fit()
    np.testing.assert_allclose(relative([forecast.DATE], free)[0], pred, atol=0.02)
    np.testing.assert_allclose(
        plate(late) @ free[2][:5] + forecast.predict(late, free),
        forecast.apply(late, lock)["free"],
        atol=0.005,
    )
    return d, h


def masses(d, h):
    from velocity import spectra

    f = Fit(d, h)
    results = f.search()
    best = results[0]
    from tilt import start

    duplicate = list(best)
    duplicate[1] = best[1].copy()
    duplicate[1][2] += 1
    np.testing.assert_allclose(start(duplicate), start(best), atol=1e-12)
    assert abs(start(best)[2]) <= 0.5
    u = pd.read_csv(ROOT / "hip.csv")
    v = spectra(d).dropna(subset=["bend"])
    assert len(u) == 76 and len(v) == 22
    print(
        "full",
        best[0],
        best[-1],
        "different period min",
        min(r[0] for r in results if abs(r[1][0] - best[1][0]) > 0.2),
    )
    print("rv coupling", np.polyfit(v.bend, v.radial_velocity, 1))
    for label, kw in [
        ("main", {}),
        ("Hip", {"u": u}),
        ("spectra", {"v": v}),
        ("Hip+spectra", {"u": u, "v": v}),
    ]:

        def fit(**args):
            return min(
                [
                    physical(f, best, sign=sign, **kw, **args)
                    for sign in ((-1, 1) if "v" in kw else (1,))
                ],
                key=lambda a: a[0][0],
            )

        a, b = fit()
        if label == "Hip":
            np.testing.assert_allclose(
                a[-1][[0, 7, 8]], [27.446, 2.230, 0.5135], atol=0.003
            )
        print(label, round(a[0], 3), a[-1].round(4), b["costs"].round(2))
        if "v" in kw:
            continue
        print(
            "WD mass costs",
            np.round(
                [
                    fit(mass=m)[0][0] - a[0]
                    for m in (0.40, 0.443, 0.47, 0.50, 0.53, 0.60, 0.70)
                ],
                3,
            ),
        )
        print(
            "visible mass costs and WD",
            [
                (round(z[0] - a[0], 2), round(z[-1][-1], 4))
                for z in (fit(m1=m)[0] for m in (1.54, 1.714, 2.0, 2.2, 2.4, 2.6, 2.8))
            ],
        )
    np.testing.assert_allclose(
        best[-1][[0, 4, 7, 8]], [27.098, 23.581, 2.397, 0.539], atol=0.004
    )

    # Alternative centroids, outer acceleration, calibration and season deletions.
    def values(g):
        return [physical(g, best, u=aux)[0][-1][[0, 7, 8]] for aux in (None, u)]

    variants = []
    for a in [
        Fit(d, h, acc=0),
        Fit(d, h, acc=0.055),
        Fit(d, h, light=0.002),
        Fit(d, h, floor=0.1),
        Fit(d, h, floor=0.6),
        *[Fit(data(k)[0], h) for k in ("agis_al", "all_al")],
    ]:
        variants.append(values(a))
    print("sensitivity [P, visible, WD]", np.round(variants, 3))
    semesters = np.floor((d.mjd - REF) / 182.625)
    for seq in (
        [Fit(d[semesters != s], h) for s in sorted(set(semesters))],
        [Fit(d, np.delete(h, i, axis=0)) for i in range(5)],
    ):
        print(
            "deletions",
            len(seq),
            np.round(np.percentile([values(g) for g in seq], [0, 100], axis=0), 4),
        )
    # Shift all four WFPC2 positions together. Errors from a common
    # plate solution need not average away over different visits.
    corr = []
    for angle in np.arange(0, 360, 45):
        a = h.copy()
        pos = en(h)[:4] + 15 * np.array(
            [np.sin(np.deg2rad(angle)), np.cos(np.deg2rad(angle))]
        )
        a[:4, 1] = np.linalg.norm(pos, axis=1)
        a[:4, 2] = np.degrees(np.arctan2(*pos.T)) % 360
        corr.append(values(Fit(d, a)))
    print("correlated WFPC2", np.round(np.percentile(corr, [0, 100], axis=0), 4))
    # Add optional colour or fast-orbit terms to positions only.
    P, e, T = FROZEN[0, :3]
    inner = xy(d.mjd.values, P, e, -2 * np.pi * T)
    fast = np.einsum("ij,ik->ijk", phi(d), inner).reshape(len(d), 4)
    from scipy.optimize import least_squares

    for extra in [d.color.values[:, None], fast]:

        def cost(q, full=False):
            z = Fit(d.assign(al=d.al.values - extra @ q[4:]), h)
            return z.residual(q[:4], details=full)

        r = least_squares(cost, np.r_[best[1], np.zeros(extra.shape[1])], x_scale="jac")
        print(
            "extra parameters",
            r.x[4:].round(4),
            2 * r.cost,
            cost(r.x, True)[2].round(4),
        )
    return best


def uncertainty(c, v, alias):
    """Retrospective forecast stress. Keep the exact four locks separate."""
    import aliases as a
    from hermes import crossed
    from split import line
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    from astropy import units as u

    t = v.mjd.to_numpy()
    y = v.separation.to_numpy()
    observed = c.mean(axis=0)

    # Include a geocentric light-time correction as a scale check on the
    # original archive-MJD lock. Observatory vs geocentre is <= 22 ms.
    def bary(dates):
        utc = Time(
            dates,
            format="mjd",
            scale="utc",
            location=EarthLocation.from_geocentric(0, 0, 0, "m"),
        )
        return (
            utc.tdb
            + utc.light_travel_time(
                SkyCoord(66.15635, 33.95937, unit=u.deg), ephemeris="builtin"
            )
        ).mjd

    dates = bary(a.EXT)
    print("time correction (min)", (dates - a.EXT) * 1440)
    print(
        "HERMES after time correction",
        np.abs([line(dates, p) for p in FROZEN]).round(3),
    )
    for k, p in enumerate(FROZEN):
        if k == 1:
            models = a.catalogue()
        else:
            models = [
                a.local(t[r], y[r], p)[0]
                for g in (a.group(t), np.floor((t - REF) / 365.25))
                for r in [g != j for j in np.unique(g)]
            ]
            for z in [np.hypot(y, x) for x in (5, 10, 15)] + [
                np.sqrt(np.maximum(y * y - 25, 0))
            ]:
                models.append(a.local(t, z, p)[0])
        d = np.array([line(dates, q) for q in models])
        rms = np.array([crossed(observed, q) for q in d])
        print(
            "forecast stress",
            k,
            len(d),
            np.round([abs(d).min(0), abs(d).max(0)], 2),
            np.round([rms.min(), np.median(rms), rms.max()], 5),
        )
    # The eccentric half-period solution was identified after looking
    # at HERMES. It is a stress test, not a fifth fixed prediction.
    import tides

    q = pd.read_csv(ROOT / "light.csv.gz")
    print(
        "retrospective rival",
        alias,
        crossed(observed, line(a.EXT, alias)),
        tides.photometric(alias),
        tides.sweep(q, alias),
    )
    days = a.windows(v)[[4, 13, 21, 25]]
    when = bary(days[:, 0])
    jan = np.abs([line(when, p) for p in [*FROZEN, alias]])
    print(
        "Jan UTC (5, 14, 22, 26), rows 16.8, catalogue, local, 18.2, 8.4", jan.round(3)
    )
    print("approximate ranges", days[:, [2, 3, 5, 6]].round(3))
    assert abs(alias[0] - 8.404) < 0.01 and jan[0, 1] - jan[-1, 1] > 12
    assert abs(tides.score(q, alias)[0]) < 1 and tides.photometric(alias)[1] < 3.3
    print(
        "distance pc (single, equal pair, orbit)",
        30.1,
        30.1 * np.sqrt(2),
        1000 / 23.581,
    )


def evidence():
    with np.load(ROOT / "profiles.npz") as a:
        c = a["hermes"]
        f = np.full((23, 961), np.nan)
        f[:, a["pixels"]] = 1.0 - a["absorption"].astype(float)
    v = pd.read_csv(ROOT / "spectra.csv", dtype={"transit_id": str})
    return c, f, v


def velocities(f, v):
    import aliases as a
    import split

    t = v.mjd.to_numpy()
    r = split.trial(f, v)
    # One unresolved minimum is flat within a linear interpolation cell.
    # Require both fits to be effectively single AND the zero split to
    # reproduce its residual. Do not relax any other transit.
    unresolved = v.transit_id.eq("78622435253704180").to_numpy()
    assert unresolved.sum() == 1
    assert max(r[unresolved, 2].item(), v.separation[unresolved].item()) < 0.5
    np.testing.assert_allclose(r[unresolved, 4], r[unresolved, 5], rtol=0, atol=1e-10)
    np.testing.assert_allclose(r[~unresolved, 2], v.separation[~unresolved], atol=0.03)
    local, cost = a.local(t, np.where(unresolved, 0, r[:, 2]))
    print("re-extracted, unresolved set to zero", local, cost)
    assert abs(local[0] - FROZEN[0, 0]) < 0.0001 and abs(cost - 219.59) < 0.6
    np.testing.assert_allclose(abs(split.line(t, FROZEN[0])), v.frozen16, atol=0.001)
    np.testing.assert_allclose(r[:, 3], v.catalogue6, atol=0.001)
    y = v.separation.values
    paths = split.fits(t, y)
    z = paths[0][1]
    np.testing.assert_allclose(z, FROZEN[0], atol=0.0003)
    print("separation RSS", [(round(i[1][0], 5), round(i[0], 2)) for i in paths[:4]])
    assert abs(paths[0][0] - 217.98) < 0.04
    print("maxima across visits")
    u, s, ev = a.shape(f)
    assert np.allclose(u, v.curvature.values, rtol=0, atol=1e-7)
    for k, q in enumerate([y**2, a.blind(f), u, s]):
        fr, m = a.bank(t, q)
        n = int(np.sum(m[1:] >= m[0]))
        print(k, 2 / fr, round(float(m[0]), 5), n)
        assert n == [2, 285, 16, 18][k]
    print("PCA variance", ev)
    b = a.explore(t, y)
    print("next restricted-grid minima", b[b[:, 0] > 300][:3].round(3))
    assert np.isclose(b[0, 0], 218, atol=0.1) and b[b[:, 0] > 300][0, 0] > 700
    drops = a.leave(t, y)
    print(
        "delete a day",
        drops[:, 0, 0].min(),
        drops[:, 0, 0].max(),
        np.sqrt(len(drops) - 1) * drops[:, 0].std(0),
    )
    rms = np.sqrt(drops[:, :, 1].sum(axis=0) / len(y))
    print("predict omitted RMS", rms)
    np.testing.assert_allclose(rms, [4.50, 8.82, 9.34], atol=0.05)
    system, seasons, angle = a.compare(t, y, v)
    print(
        "kernel limits",
        system[:, 0].min(),
        system[:, 0].max(),
        "years",
        seasons.min(0),
        seasons.max(0),
        "scan",
        angle,
    )
    print(
        "periastron mass products",
        1.036149e-7 * FROZEN[:, 0] * FROZEN[:, 4] ** 3 * (1 - FROZEN[:, 1] ** 2) ** 1.5,
    )
    # Largest mismatch of the printed DR4 shape (no line identification needed).
    print(
        "single velocities and line separations",
        np.std(v.radial_velocity),
        np.std(v.single_shift),
        y.min(),
        y.max(),
    )
    print("empirical paired depth", np.median(r[y > 20, 4:6], axis=0))
    w = a.windows(v)
    print("future separation", w[[4, 21, 25]].round(2))
    np.testing.assert_allclose(w[[4, 21, 25], 1], [0.86, 2.70, 43.44], atol=0.02)
    assert w[21, 3] < w[21, 5] and w[25, 2] > w[25, 6]
    return b[b[:, 0] > 300][0, 1:6]


def inject(profiles, n=256):
    # Make empirical binary line profiles from the two HERMES nights, not
    # the RVS template used in the fit. Compare fitted differential spread.
    from scipy.interpolate import CubicSpline
    from hermes import profile

    rng = np.random.default_rng(51726)
    v = np.arange(-130, 131)
    base = profiles[:, 1, :]
    null = []
    positive = []
    # HERMES blocks share a night. No false-alarm probability inferred.
    for _ in range(n):
        i, j = rng.integers(len(base), size=2)
        a, b = base[i], base[j]
        b = b / np.max(b) * np.max(a)
        # Use a range of flux ratios, retain each real metal-line shape.
        s = rng.uniform(0.35, 0.65)
        u = CubicSpline(v, b)
        for delta, out in [(0, null), (16.01, positive)]:
            mix = s * u(v + delta / 2) + (1 - s) * u(v - delta / 2)
            z, _ = profile([None, a, mix])
            out.append(z[1])
    return np.array([null, positive])


def high_resolution(c):
    from hermes import test_profiles, profile, crossed, joint_cc

    pred, scores, average = test_profiles(c)
    print("two-epoch forecasts", pred.round(3))
    print("commuted RMS", average, "block winners", np.argmin(scores, axis=1))
    np.testing.assert_allclose(average, [0.00232, 0.01217, 0.01664, 0.03861], atol=2e-5)
    assert (np.argmin(scores, axis=1) == 0).all()
    for weight in (0.35, 0.65):
        t = [crossed(c.mean(axis=0), p, weight) for p in pred]
        print("weight", weight, np.round(t, 5))
        assert np.argmin(t) == 0
    best = []
    for name in (None, "gaussian", "rotation"):
        z, out = profile(c.mean(axis=0), rival=name)
        print("double versus smooth", name, z, out[0])
        best.append(out[0])
        if name is None:
            np.testing.assert_allclose(z, [0.84, 16.67, 0.507], atol=0.02)
    assert min(best[1:]) > 6 * best[0]
    individual = np.array(
        [
            [
                profile(p)[0][1],
                *[profile(p, rival=k)[1][0] for k in (None, "rotation", "gaussian")],
            ]
            for p in c
        ]
    )
    assert np.all(individual[:, 1, None] < individual[:, 2:])
    print(
        "by interval",
        individual[:, 0].round(3),
        "fit windows",
        [round(profile(c.mean(axis=0), region=r)[0][1], 2) for r in (25, 35, 45)],
    )
    print("two-profile description", joint_cc(c.mean(axis=0)))
    print(
        "recovery with real block mismatches",
        np.percentile(inject(c), [5, 50, 95], axis=1),
    )


def light():
    import tides

    q = pd.read_csv(ROOT / "light.csv.gz")
    print("residual light peaks", [tides.scan(q, flux) for flux in ("sap", "pdc")])
    assert len(q) == 5177 and q.n.sum() == 76373
    for i, p in enumerate(FROZEN[:2]):
        print("TESS trial", p[0], tides.photometric(p))
        for flux in ("sap", "pdc"):
            r = tides.sweep(q, p, flux)
            print(
                flux,
                r.round(3),
                [
                    tides.score(z, p, flux)[0].round(3)
                    for z in [q[q.sector < 50], q[q.sector >= 50]]
                ],
            )
            if flux == "sap":
                assert abs(r[0] - [95.25, -1.751][i]) < 0.1
        print(
            "sector SAP",
            np.round([tides.score(z, p)[0] for k, z in q.groupby("sector")], 2),
        )


if __name__ == "__main__":
    c, f, v = evidence()
    alias = velocities(f, v)
    high_resolution(c)
    uncertainty(c, v, alias)
    light()
    d, h = sky()
    masses(d, h)
    print("PASS | 56 Persei: probable 16.8-day pair, unresolved white-dwarf mass")
