"""Compare Varda's Gaia-only barycenter with the silhouette in September 2018.

Distances in au, times JD TDB, positions ICRS, sky pairs east and north.
The five sites and ten contacts are Souami et al. (2020), Tables 3-4.
The published ellipse (Table 5) is checked separately from the forecast.
"""

import erfa
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

from checks import jack, peak, years
from motion import (
    AU,
    MAS,
    ORB,
    beta,
    estimate,
    geometry,
    group,
    load,
    refine,
    relative,
    setup,
    signal,
)

GM = np.array(
    [
        1.3271244004127942e11,
        22031.86855,
        324858.592,
        403503.235625,
        42828.3758,
        126712764.1,
        37940584.8,
        5794556.4,
        6836527.1,
    ]
) * (86400.0**2 / AU**3)
C_AUDAY = 299792.458 * 86400 / AU


def unit(rd):
    return np.cross(*np.moveaxis(geometry(rd), 1, 0))


def norm(v):
    return np.sqrt((v * v).sum(axis=-1))


def direction(v):
    return v / norm(v)[..., None]


class Solar:
    def __init__(self, p):
        self.planets = CubicSpline(p["jd"], p["bodies"], extrapolate=False)
        self.scale = np.r_[np.ones(3), np.full(3, 1 / 365.25)] * 46.0 / MAS


def seed(rd, times, obs, epoch):
    # A uniform rectilinear motion gives a starting point from Gaia alone.
    axes = geometry(rd)
    J = np.concatenate([axes, (times - epoch)[:, None, None] * axes], axis=2)
    b = (axes @ obs[:, :, None]).ravel()
    return np.linalg.lstsq(J.reshape(-1, 6), b, rcond=None)[0]


def derivatives(orbit, ts, obs, defl=True):
    """Orbit and Cartesian state derivatives, with retarded-time correction.

    For linearization only, neglect the angular derivative of the small
    gravitational bend. Recompute the full direction at every iteration.
    """

    def rhs(t, y):
        r = orbit.planets(t) - y[:3]
        g = GM / norm(r) ** 3
        tensor = 3 * r.T @ ((g / norm(r) ** 2)[:, None] * r) - g.sum() * np.eye(3)
        j = y[6:].reshape(6, 6)
        return np.concatenate([y[3:6], g @ r, j[3:].ravel(), (tensor @ j[:3]).ravel()])

    y0 = np.r_[orbit.x0, np.eye(6).ravel()]
    steps = [
        solve_ivp(
            rhs,
            (orbit.zero, j),
            y0,
            method="DOP853",
            rtol=3e-13,
            atol=3.0e-15,
            dense_output=True,
        )
        for j in (min(ts.min() - 2, orbit.zero - 2), max(ts.max() + 1, orbit.zero + 1))
    ]
    assert all(s.success for s in steps)
    tp = ts
    for _ in range(4):
        xyz = np.empty((len(ts), 42))
        for i, m in enumerate([tp <= orbit.zero, tp > orbit.zero]):
            if m.any():
                xyz[m] = steps[i].sol(tp[m]).T
        tp = ts - norm(xyz[:, :3] - obs) / C_AUDAY
    r = xyz[:, :3] - obs
    p = direction(r)
    v = xyz[:, 3:6]
    J = xyz[:, 6:].reshape(-1, 6, 6)[:, :3, :] * orbit.scale
    delay = (p[:, None, :] @ J) / (C_AUDAY + np.sum(v * p, axis=1))[:, None, None]
    J = J - v[:, :, None] * delay
    J = (J - p[:, :, None] * (p[:, None, :] @ J)) / norm(r)[:, None, None]
    if defl:
        for j in (0, 5, 6):
            b = orbit.planets(ts)[:, j]
            p = erfa.ld(
                GM[j] / GM[0],
                p,
                direction(xyz[:, :3] - b),
                direction(obs - b),
                norm(obs - b),
                1e-7,
            )
    return p, J, norm(r)


def adjust(orbit, rd, ts, obs):
    axes = geometry(rd)
    ref = unit(rd)
    orbit.zero = ts.mean()
    orbit.x0 = seed(rd, ts, obs, orbit.zero)
    for i in range(12):
        p, J, d = derivatives(orbit, ts, obs)
        r = (axes @ (p - ref)[:, :, None])[:, :, 0] * MAS
        D = (axes @ J) * MAS
        dx = np.linalg.lstsq(D.reshape(-1, 6), r.ravel(), rcond=None)[0]
        if norm(dx) < 1.0e-3:
            return r, D, d
        orbit.x0 -= dx * orbit.scale
    raise ArithmeticError("Non-convergent solar orbit")


# Longitude west & latitude north (d,m,s), elev. m, times s from UTC
# 03:34, timing errors s. TWF, MHV, YMA, CAR, FLO.
SITES = np.array(
    [
        [114, 28, 13.1, 42, 35, 1.9, 1133, -62.90, -1.17, 0.60, 0.60],
        [114, 35, 48.9, 35, 1, 54.1, 184, -3.01, 65.27, 0.76, 0.30],
        [114, 26, 10.5, 32, 39, 34.0, 97, 17.10, 86.39, 0.60, 0.59],
        [111, 57, 7.9, 33, 48, 42.9, 654, 12.39, 79.52, 0.47, 0.47],
        [111, 21, 0.6, 33, 0, 54.3, 484, 23.30, 86.75, 0.13, 0.15],
    ]
)


def ellipse(param, xy):
    x, y, major, eps, pa = param
    a, b = (xy - [x, y]).T
    c, s = np.cos(np.deg2rad(pa)), np.sin(np.deg2rad(pa))
    r = norm(xy - [x, y])
    return r * (
        1 - major / np.sqrt(((s * a + c * b) / (1 - eps)) ** 2 + (c * a - s * b) ** 2)
    )


def limb(plane, err, keep=None):
    if keep is None:
        keep = np.ones(len(err), bool)

    def res(params):
        return (ellipse(params, plane) / err)[keep]

    fit = least_squares(
        res,
        [0.0, 0.0, 383.0, 0.066, 67],
        bounds=([-100, -100, 315, 0, -110], [100, 100, 490, 0.4, 180]),
    )
    assert fit.success
    return fit.x, 2 * fit.cost


# Souami et al. Tables 2 and 5. Tangent-plane difference is measured,
# absolute reference position is updated with the star at the event date.
ALPHA = 15 * (17 + 18 / 60 + 25.12481 / 3600)
DELTA = -(2 + 5 / 60 + 14.4282 / 3600)
PUBLISHED = np.array([ALPHA, DELTA])
LIMB = np.array([15 * 0.00491 * np.cos(np.deg2rad(DELTA)), 0.1227]) * 1000
KM = AU * 46.6335 / MAS


def star_at_event(data, release=4):
    if release == 2:
        return PUBLISHED
    ra, dec, epoch, plx, pmx, pmy, _ = data["stars"][release - 3]
    rd = np.array([ra, dec])
    dt = (float(data["te"]) - 2451545) / 365.25 + 2000 - epoch
    motion = np.array([pmx, pmy]) * dt - plx * geometry(rd[None])[0] @ data["ev"]
    return rd + motion / [np.cos(np.deg2rad(dec)), 1] / 3.6e6


def compare(orbit, te, earth, star, limb=0.0, defl=True):
    """Barycenter displacement from a shadow, positive if east or north."""
    p, J, _ = derivatives(orbit, np.array([te]), earth[None], defl=defl)
    b = unit(star[None])[0]
    if defl:
        for j in (0, 5, 6):
            delta = earth - orbit.planets(te)[j]
            b = erfa.ld(GM[j] / GM[0], b, b, direction(delta), norm(delta), 1.0e-7)
    axes = geometry(star[None])[0]
    return axes @ (p[0] - b) * MAS - limb, axes @ J[0] * MAS


def fit_scans(data, mp, cc, archive=False, quality=0, absolute=False):
    """Derive an absolute orbit from the CCDs without using a JPL small-body ephemeris."""
    orbit = Solar(data)
    if mp == 174567:
        ts = data["times"]
        obs = data["archive_obs" if archive else "obs"]
        meas, corr, pa = data["meas"], data["corrections"], data["pa"]
        if absolute:
            corr = np.zeros_like(corr)
        ids = data["transit"]
        np.testing.assert_array_equal(np.unique(ids), load(mp)["transit_id"])
    else:
        a = cc[str(mp)]
        ids, ts, meas, corr, pa, obs = (
            a[:, 0],
            a[:, 1],
            a[:, 2:4],
            a[:, 4:6],
            np.deg2rad(a[:, 6]),
            a[:, 7:],
        )
    # Obtain an expansion point from the smooth directions. Restore the
    # original measured direction, including its residual, for every CCD.
    rd = meas - corr / 3.6e6 / np.c_[np.cos(np.deg2rad(meas[:, 1])), np.ones(len(ts))]
    g = np.c_[np.sin(pa), np.cos(pa)]
    r, J, _dist = adjust(orbit, rd, ts, obs)
    au = (r * g).sum(1)
    print(
        mp,
        "RMS and max smooth direction, max along scan (mas)",
        np.round([np.std(r), np.max(abs(r)), max(abs(au))], 5),
    )
    y = ((geometry(rd) @ (unit(meas) - unit(rd))[:, :, None])[:, :, 0] * g).sum(
        1
    ) * MAS - au
    design = (J * g[:, :, None]).sum(1)
    # Use medians for 1 vote per transit, requiring three or more strips.
    order = np.unique(ids)
    mask = np.ones(len(ts), bool)
    if quality:
        mask = (cc["quality"][:quality].all(0) if mp == 174567 else cc[f"good_{mp}"])
    good = np.array([np.sum((ids == i) & mask) >= 3 for i in order])
    sel = [(ids == i) & mask for i in order[good]]

    def med(z):
        reducer = np.mean if absolute else np.median
        return np.stack([reducer(z[ix], axis=0) for ix in sel])

    if mp == 174567 and quality == 0 and not absolute:
        assert np.max(abs(r)) < 0.1 and np.max(abs(au)) < 0.03
        assert np.max(abs(med(y) - load(mp, clean=False)["al_orbit_residual"])) < 0.02
    return orbit, med(design), med(y), good, med(ts), med(pa)


def limb_check(orbit, data):
    te = float(data["te"])
    dt = SITES[:, 7:9].ravel()
    vv = derivatives(orbit, te + dt / 86400, data["contact_earth"], False)[0]
    v0 = derivatives(orbit, np.array([te]), data["ev"][None], False)[0][0]
    axes = geometry(PUBLISHED[None])[0]
    plane = (data["stations"] - (vv - v0) * MAS * KM) @ axes.T - KM * LIMB
    err = SITES[:, 9:].ravel() * 10.86
    p, cost = limb(plane, err)
    checks = np.array(
        [limb(plane, err, np.repeat(np.arange(5) != i, 2))[0] for i in range(5)]
    )
    print(
        "Limb (east, north, major km, flattening, PA), cost", p.round(4), round(cost, 3)
    )
    print("One station removed, max center offset mas", max(norm(checks[:, :2])) / KM)
    assert norm(p[:2]) < 0.2 * KM and max(norm(checks[:, :2])) < 0.30 * KM
    return plane, p


def track(a, phase):
    t = np.array(
        [2458371.5 + (3 + 34 / 60) / 24]
    )  # UTC, consistent with relative.csv and scans.csv
    vec = relative(t, np.array([[*PUBLISHED, 46.6335]]), ORB[174567], phase)[0]
    return vec, setup(a, 174567, phase)[1]


def bins(x, edges=(55, 105)):
    return x[:, None] * np.eye(len(edges) + 1)[np.digitize(abs(x), edges)]


def predict_center(D, F, c, observed, terms, vec, keep):
    """No supplied moon mass in any of the scan terms.

    Predict COM minus the occulted body. In addition to direct projection
    report an anisotropic fit with 3 mas/scan and 0.5 mas/event per axis.
    These weights describe geometry only. Use grouped deletions for errors.
    """
    X = np.c_[D, terms][keep]
    assert np.linalg.matrix_rank(X) == X.shape[1]
    H = np.c_[F, np.zeros((2, X.shape[1] - 6))] @ np.linalg.pinv(X)
    v = c + H @ observed[keep]
    w = np.linalg.solve(9 * H @ H.T + 0.5**2 * np.eye(2), vec)
    along = v @ vec / (vec @ vec)
    transverse = v @ np.array([-vec[1], vec[0]]) / norm(vec)
    return np.r_[along, w @ v / (w @ vec), v, transverse], H


def controls(data, cc, ph, vec, own, quality):
    """Absolute apparent positions at PDS virtual stations. Stars already include parallax."""
    import csv

    with open("shadows.csv", encoding="utf-8") as f:
        events = {int(row["seq"]): row for row in csv.DictReader(f)}
    cache = {}
    ledger = []
    lengths = {}
    for ix, i in enumerate(cc["events"]):
        row = events[i]
        mp = int(row["mp"])
        if mp not in cache:
            cache[mp] = own if mp == 174567 else fit_scans(data, mp, cc, quality=quality)
        orb, D, y, _good, ts, pa = cache[mp]
        assert len(ts) >= 12 and len(set(((ts - 2451544.5) / 365.25).astype(int))) >= 3
        te = cc["time"][ix]
        observer = (
            cc["earth"][ix]
            + np.array([float(row["pos" + str(j)]) for j in range(1, 4)]) / AU
        )
        star = np.array([float(row["raStar"]), float(row["decStar"])])
        c, F = compare(orb, te, observer, star)
        # Put the same angular orbit on the control scans, projecting
        # on their own scan angles, retaining Varda's viewing geometry.
        fake = relative(
            ts - 69.184 / 86400,
            np.tile([*PUBLISHED, 46.6335], (len(ts), 1)),
            ORB[174567],
            ph,
        )
        xx = (fake * np.c_[np.sin(pa), np.cos(pa)]).sum(1)
        if mp == 174567:
            xx = track(load(mp), ph)[1]
        s = []
        for terms in [np.zeros((len(ts), 0)), bins(xx)]:
            res = predict_center(D, F, c, y, terms, vec, np.isfinite(ts))[0]
            s.append(np.r_[res[2:4], norm(res[2:4]), res[0] * norm(vec)])
        print(
            "Shadow",
            i,
            mp,
            len(ts),
            "EN, length, parallel (mas), plain and moon terms",
            np.round(s, 3),
        )
        ledger.append((i, mp, row["tier"], np.array(s)))
        if mp == 174567:
            varda = res
        if row["tier"] == "primary":
            lengths.setdefault(mp, []).append(np.array(s)[:, 2])
    rms = np.sqrt(np.mean([np.mean(np.square(a), 0) / 2 for a in lengths.values()], 0))
    print("Bodies and RMS per axis, plain and moon terms", len(lengths), rms)
    return rms, varda, ledger


def refit_relative(a, D, F, c, y):
    """Use unrounded fitted elements and both published pole starting points."""
    t = np.loadtxt("relative.csv", delimiter=",", skiprows=1)
    r = t[t[:, 0] == 174567, 1:]
    assert len(r) == 15

    def sky(par, t, coords):
        P, s, e, i, l, node, peri = par
        # Grundy's angles use the equatorial, not ecliptic, reference plane.
        M = (
            np.deg2rad(l - peri)
            + 2 * np.pi * (t - 2455300 - coords[:, 2] / C_AUDAY) / P
        )
        E = M
        for _ in range(7):
            E = M + e * np.sin(E)
        g, I, N = np.deg2rad([peri - node, i, node])
        u = g + np.arctan2(np.sqrt(1 - e**2) * np.sin(E), np.cos(E) - e)
        X = np.array([np.cos(N), np.sin(N), 0])
        Y = np.array([-np.cos(I) * np.sin(N), np.cos(I) * np.cos(N), np.sin(I)])
        xyz = (s * (1 - e * np.cos(E)))[:, None] * (
            np.cos(u[:, None]) * X + np.sin(u[:, None]) * Y
        )
        return (
            (geometry(coords) @ xyz[:, :, None])[:, :, 0] * MAS / (AU * coords[:, 2:3])
        )

    def res(p):
        return ((sky(p, r[:, 0], r[:, 1:4]) - r[:, 4:6]) / r[:, 6:8]).ravel()

    coords = np.vstack([np.c_[a["ra"], a["dec"], a["delta"]], [*PUBLISHED, 46.6335]])
    t = np.r_[a["jd"], 2458371.5 + (3 + 34 / 60) / 24]
    pa = np.deg2rad(a["position_angle_scan"])

    def score(par):
        s = sky(par, t, coords)
        x = np.sum(s[:-1] * np.c_[np.sin(pa), np.cos(pa)], axis=1)
        return predict_center(D, F, c, y, bins(x), s[-1], np.isfinite(x))[0][0]

    for start in [
        [5.75063, 4812, 0.0181, 101, 95.6, 3, 304],
        [5.75054, 4805, 0.0247, 85.1, 50.9, 319.5, 273],
    ]:
        for count in (12, 15):
            ft = least_squares(
                lambda p, n=count: res(p)[: 2 * n], start, x_scale="jac", xtol=1.0e-11
            )
            assert ft.success
            print(
                "Pairs, start, P, cost, cost on remaining, B",
                count,
                start[3],
                round(ft.x[0], 8),
                round(2 * ft.cost, 3),
                round(np.sum(res(ft.x)[2 * count :] ** 2), 2),
                round(score(ft.x), 5),
            )
    # Linearized orbit covariance carries the observed lack of fit. Do
    # not treat the two pole starts as independent measurements.
    draw = np.random.default_rng(101).multivariate_normal(
        ft.x, 2 * ft.cost / 23 * np.linalg.inv(ft.jac.T @ ft.jac), 1024
    )
    print("B scatter from relative-orbit errors", np.std([score(p) for p in draw]))


def challenge(a, data, cc, c, D, F, y, ph, x, vec, v, H, predict, original):
    from checks import light_laws

    pa = np.deg2rad(a["position_angle_scan"])
    b = bins(x)
    modes = {
        "no image term": np.zeros((len(x), 0)),
        "linear": x,
        "cubic": np.c_[x, x**3],
        "quintic": np.c_[x, x**3, x**5],
        "signed": np.c_[b, abs(b)],
        "angle": np.c_[
            b, np.sin(2 * pa), np.cos(2 * pa), np.sin(3 * pa), np.cos(3 * pa)
        ],
        "time": np.c_[b, x * (a["jd"] - 2457800) / 365],
        "flux": np.c_[b, x * (a["g_mag"] - 20.4)],
    }
    for name, term in modes.items():
        if not np.isfinite(term).all():
            continue
        print("Response", name, predict(term).round(5))
    estimates = []
    for left in range(30, 86, 5):
        for right in range(90, 131, 5):
            design = bins(x, (left, right))
            if np.min((design != 0).sum(0)) >= 5:
                estimates.append(predict(design))
    print(
        "Edges",
        len(estimates),
        np.min(estimates, axis=0).round(4),
        np.max(estimates, axis=0).round(4),
    )
    assert len(estimates) == 98
    for change in [-3, 3]:
        axis, xx = track(a, ph + change)
        print("Orbit phase (deg)", change, predict(bins(xx), axis=axis).round(5))
    t = a["jd"] - 2458371.65
    for mask in (t < 0, abs(t) > 182.625, abs(t) > 365.25):
        print("Date cut", sum(mask), predict(b, mask).round(5))
    te = float(data["te"])
    for q, archive in [(0, False), (2, False), (1, True)]:
        orb, d, z, valid, _, _ = fit_scans(data, 174567, cc, archive=archive, quality=q)
        earth = data["ev"].copy()
        if archive:
            earth += np.array(
                [
                    np.interp(te, data["times"], delta)
                    for delta in (data["archive_obs"] - data["obs"]).T
                ]
            )
        k, f = compare(orb, te, earth, star_at_event(data), LIMB)
        print(
            "CCD cut / frame",
            q,
            archive,
            valid.sum(),
            predict_center(d, f, k, z, b[valid], vec, np.ones(len(z), bool))[0].round(
                5
            ),
        )
    # Deliberately omit even the catalogue orbit used for linearization.
    # Build a different reduction from absolute CCD directions and a
    # continuous linear + cubic response on clean transit means.
    orb, d, z, valid, _, _ = fit_scans(data, 174567, cc, quality=1, absolute=True)
    k, f = compare(orb, te, data["ev"], star_at_event(data), LIMB)
    xx = x[valid]
    terms = np.c_[xx, (xx / 100.0) ** 3]
    alt = predict_center(d, f, k, z, terms, vec, np.ones(len(z), bool))[0]
    np.testing.assert_allclose(alt[:2], [0.07849, 0.07729], atol=0.0002, rtol=0)
    print("Absolute CCD directions, clean means, cubic", alt.round(5))
    for labels in (years(a), group(a["jd"])):
        out = np.stack(
            [
                predict_center(d, f, k, z, terms, vec, labels[valid] != i)[0]
                for i in np.unique(labels[valid])
            ]
        )
        print("Absolute deletion error", len(out), jack(out).round(5))
    for dr in [2, 3, 4]:
        k, _ = compare(original, te, data["ev"], star_at_event(data, dr), LIMB)
        print(
            "Star release",
            dr,
            "position wrt DR4 and B",
            (c - k).round(4),
            predict(b, offset=k)[0],
        )
    k, _ = compare(original, te, data["ev"], star_at_event(data), LIMB, False)
    print("Relative bending at Earth (mas)", (c - k).round(5))
    refit_relative(a, D, F, c, y)
    # Complete a forward experiment. For each trial, inject a displaced
    # silhouette, a different (non-binned) light response and whole-date
    # signed cross-fit errors. Use Varda's actual projection and cadence.
    groups = group(a["jd"])
    A = np.c_[D, b]
    residuals = np.zeros(len(x))
    for g in np.unique(groups):
        fit = groups != g
        z = np.linalg.lstsq(A[fit], y[fit], rcond=None)[0]
        residuals[~fit] = y[~fit] - A[~fit] @ z
    rng = np.random.default_rng(174567)
    n = 4096
    w = rng.uniform(40, 140, n)
    beta0 = beta(174567) * rng.uniform(0.85, 1.15, n)
    light = light_laws(x[:, None], beta0, w)[1 + np.arange(n) % 2, :, np.arange(n)].T
    noise = residuals[:, None] * rng.choice([-1, 1], size=(max(groups) + 1, n))[groups]
    # A synchronous first moment up to 1 mas with random orientation.
    angle = np.arctan2(
        *relative(a["jd"], np.c_[a["ra"], a["dec"], a["delta"]], ORB[174567], ph).T
    )
    spot = np.cos((angle - pa)[:, None] + rng.uniform(-np.pi, np.pi, n))
    only = vec @ H / (vec @ vec)
    print("Light-only bias, 5–95%", np.percentile(only @ light, [5, 95]))
    print(
        "Worst projected 1 mas synchronous and arbitrary shifts",
        max(abs(only @ spot)),
        sum(abs(only)),
    )
    for B in [0, 0.07, 0.14]:
        test = light - B * x[:, None] + noise + spot
        got = (vec @ (B * vec[:, None] + H @ test)) / (vec @ vec)
        print(
            "Synthetic B and 5th, median, 95th percentile, >= measured",
            B,
            np.percentile(got, [5, 50, 95]),
            sum(got >= v[0]),
        )


def analyse(audit=False, *, clean=True):
    with np.load("occultation.npz", allow_pickle=False) as f:
        data = dict(f)
    a = load(174567)
    ph = refine(np.loadtxt("relative.csv", delimiter=",", skiprows=1), 174567)[0]
    vec, x = track(a, ph)
    with np.load("comparison.npz", allow_pickle=False) as f:
        cc = dict(f)
    own = fit_scans(data, 174567, cc, quality=int(clean))
    orbit, D, y = own[:3]
    te = float(data["te"])
    c, F = compare(orbit, te, data["ev"], star_at_event(data), LIMB)
    plane, ellipse_fit = limb_check(orbit, data)
    keep = np.ones(len(x), bool)

    def predict(terms, mask=keep, obs=y, axis=vec, offset=c):
        return predict_center(D, F, offset, obs, terms, axis, mask)[0]

    base = bins(x)
    v, H = predict_center(D, F, c, y, base, vec, keep)
    print(
        "Moon vector, fraction, weighted alternative, center E/N and transverse (mas)",
        vec.round(2),
        v.round(4),
    )

    def block(z):
        results = np.stack([predict(base, z != b) for b in np.unique(z)])
        print(
            "Deletion",
            len(results),
            results.min(axis=0).round(4),
            results.max(axis=0).round(4),
            "jackknife",
            jack(results).round(4),
        )
        return jack(results), results

    err, yrs = block(years(a))
    dates, _ = block(group(a["jd"]))
    print("Formal independent-scan reference", 3 * norm(vec @ H) / (vec @ vec))
    # For the original physical models fit the state using their light
    # contribution, then subtract the primary reflex at the event.
    cases = []
    for law, width, mass in [
        ("Orcus", 55, None),
        ("Holl", 90, None),
        ("Kiss 1", 92, 0.11 / 1.11),
        ("Kiss 2", 133, 0.16 / 1.16),
    ]:
        beta0 = beta(174567)
        light = peak(x, beta0, width) if law == "Holl" else signal(x, 0, beta0, width)
        if mass is None:
            mass = estimate(D, x, y - light, 0)[0]
        delta = np.linalg.lstsq(D, y - light + mass * x, rcond=None)[0]
        case = c + F @ delta - vec * mass
        cases.append([mass, *case, case @ vec / norm(vec)])
    print("Fixed-response errors B, east and north, parallel", np.array(cases).round(4))
    rms, pds, ledger = controls(data, cc, ph, vec, own, int(clean))
    direct = np.hypot(max(err[0], dates[0]), max(0.5, rms[0]) / norm(vec))
    final = np.hypot(max(err[0], dates[0]), max(2.0, *rms) / norm(vec))
    print("B with empirical and PDS sensitivity errors", v[0], direct, final)
    print(
        "Mass (10^18 kg), q, a1 km, equal-density D km, rho 403km",
        267.5 * v[0],
        v[0] / (1 - v[0]),
        4815 * v[0],
        740 * (v[0] / (1 - v[0])) ** (1 / 3),
        2.675e20 * v[0] / (np.pi / 6 * (403000.0) ** 3) / 1000,
    )
    if audit:
        challenge(a, data, cc, c, D, F, y, ph, x, vec, v, H, predict, orbit)
    return vec, v, yrs, plane, ellipse_fit, np.array(cases), rms, pds, ledger, final
