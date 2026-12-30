"""Compare period changes with registered and historical forecasts."""

from timing import EPH, DAY
from forecast import clocks, project, seasons
from ground import offsets
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def table():
    d = pd.read_csv(ROOT / "ground.csv")
    d["time"] = offsets(d)
    return d


def bend(e):
    # Change of average orbital period, seconds -> milliseconds.
    a, b = 1000 / np.diff(e)
    return np.array([a, -(a + b), b])


def earlier(star, z):
    if star == "DE":
        return DAY * (0.000057 + 1.294e-7 * z - 1.74e-11 * z * z)
    return clocks(star, z)["Pulley"]


def summary(star, r, report=True):
    e, y, s = seasons(star, r)
    late = "RR97" if star == "RR" else "DE76"
    k = r[late]
    j = 0 if star == "DE" else -1
    pred, err, b, be = project(star, r, k["epoch"])
    delta = k["time"] - y[j]
    ds = np.hypot(k["err"], s[j])
    vals = np.array([e[[0, -1]], y[[0, -1]], s[[0, -1]]])
    ep, obs, err3 = np.c_[vals, [k["epoch"], k["time"], k["err"]]]
    c = bend(ep)
    slope = c @ obs
    es = np.linalg.norm(c * err3)
    factor = 2 / ((ep[-1] - ep[0]) * EPH[star][1] * DAY * 1000)
    models = clocks(star, ep)
    if star == "DE":
        models["Pulley22"] = earlier(star, ep)
    changed = {key: c @ val for key, val in models.items()}
    chrono = (k["time"] - pred["linear"]) / np.hypot(k["err"], err)
    if report:
        print(
            star,
            "change",
            np.round([delta, ds, delta / ds], 2),
            "pred (s)",
            {
                p: np.round([v, (v - k["time"]) / np.hypot(err, k["err"])], 2).tolist()
                for p, v in pred.items()
            },
        )
        print(
            "first / last slopes (ms), change, equiv Pdot in 1e-11",
            np.round(
                np.r_[
                    np.diff(obs) / np.diff(ep) * 1000,
                    slope,
                    es,
                    slope * factor * 1e11,
                    es * factor * 1e11,
                ],
                3,
            ),
        )
        if star == "RR":
            # Qian et al. original equations 1 and 3, distinct from the
            # later Table 8 convention retained for the frozen forecast.
            q = DAY * (
                0.000067
                - 1.14e-8 * ep
                - 0.000064
                + 1.79e-8 * ep
                + 1.27e-12 * ep**2
                + 0.000165 * np.sin(np.deg2rad(0.02590 * ep + 169.2))
            )
            print(
                "Qian 2012 original, vs linear ref (s), change (ms)",
                q.round(2),
                round(float(c @ q), 2),
            )
        print("shape (ms)", {key: round(float(x), 2) for key, x in changed.items()})
        print("alternate period changes")
        for u in ["variants", "edges"]:
            m = np.array(
                [
                    np.mean([r[name][u] for name in g], axis=0)
                    for g in (
                        [["DE16"], ["DE49"], ["DE76"]]
                        if star == "DE"
                        else [["RR3", "RR4", "RR5"], ["RR30", "RR32"], ["RR97"]]
                    )
                ]
            )
            print(u, np.round(c @ m, 2))
        print(
            "effective independent time stress 1.5s each",
            np.linalg.norm(c * np.hypot(err3, 1.5)),
            "shared season worst",
            abs(c) @ err3,
        )
    return ep, obs, err3, slope, es, changed, chrono


def historical():
    d = table()
    for (star, p), z in d.groupby(["star", "paper"]):
        e = z.epoch.values
        y = z.time.values
        print(
            star,
            p,
            len(z),
            "med obs - printed (s)",
            {k: round(float(np.median(y - v)), 2) for k, v in clocks(star, e).items()},
        )
        if p == "Pulley22":
            print(
                "overlap medians",
                [
                    np.round([np.median(w.epoch), np.median(w.time), len(w)], 2)
                    for w in (
                        [
                            z[z.epoch < 17200],
                            z[z.epoch.between(17200, 18500)],
                            z[z.epoch > 18500],
                        ]
                        if star == "DE"
                        else [z[z.epoch.between(24900, 25620)], z[z.epoch > 25620]]
                    )
                ],
            )
    track = np.loadtxt(ROOT / "trend.csv", delimiter=",")
    a = track[track[:, 0] > 27200]
    print(
        "RR Fig 15",
        a[0],
        a[-1],
        np.ptp(a[:, 1]),
        np.diff([np.median(a[:3, 1]), np.median(a[-3:, 1])]),
    )


def envelope(star, e):
    # Conservative outer envelope within the independent published ranges.
    # Each sinusoidal phase/frequency grid is padded by the analytic
    # derivative bound across a half cell. No Gaussian-prior interpretation.
    c = bend(e)

    def wave(omega, dw, ph, dp, amp):
        angles = np.linspace(omega - dw, omega + dw, 301)[:, None] * e
        y = (np.exp(1j * angles) @ c)[:, None] * np.exp(
            1j * np.linspace(ph - dp, ph + dp, 201)
        )
        y = y.imag
        gap = abs(c) @ (np.abs(e) * dw / 300 + dp / 200)
        z = np.outer([y.min() - gap, y.max() + gap], amp)
        return np.array([z.min(), z.max()])

    def quad(lo, hi):
        return np.sort((c @ e**2) * DAY * np.array([lo, hi]))

    if star == "DE":
        freq = 2 * np.pi * EPH["DE"][1] / (365.25 * np.array([11.58, 10.86]))
        sin = wave(
            freq.mean(),
            np.ptp(freq) / 2,
            np.radians(135.55),
            np.radians(12.5),
            [23.07, 33.09],
        )
        q = quad(-0.675e-11, -0.545e-11)
        return dict(
            Han=q + sin,
            decay=q,
            doubled=2 * q + sin,
            fast=2 * q,
            Pulley22=quad(-1.80e-11, -1.68e-11),
        )
    amp = lambda a, b: DAY * 10.0 ** np.array([a - b, a + b])
    return dict(
        one=wave(3.16e-4, 0.04e-4, -3.06, 0.08, amp(-3.78, 0.02))
        + quad(-0.65e-12, -0.55e-12),
        two=wave(3.5e-4, 0.1e-4, 2.9, 0.1, amp(-3.86, 0.04))
        + wave(1.4e-4, 0.2e-4, -0.7, 0.4, amp(-3.63, 0.1))
        + quad(-0.35e-12, 0.40e-12),
        Qian=wave(4.25e-4, 0.02e-4, 2.95, 0.01, amp(-3.78, 0.13))
        + quad(0.605e-12, 0.665e-12),
        Pulley=quad(-1.2e-13, -1.0e-13),
    )


def physics(star, ep, slope):
    # Apparent period difference -> angular momentum only for a circular,
    # constant-mass binary. For apsidal precession use small-e timing amplitude.
    p = EPH[star][1] * DAY
    m1, m2 = (0.51, 0.41) if star == "DE" else (0.453, 0.168)
    G = 6.67430e-11
    sun = 1.98847e30
    a = (G * sun * (m1 + m2) * (p / (2 * np.pi)) ** 2) ** (1 / 3)
    J = m1 * m2 / (m1 + m2) * sun * np.sqrt(G * sun * (m1 + m2) * a)
    f = slope / (1000 * p)
    K = abs(slope) / np.abs(bend(ep)).sum()
    year = 11.22 if star == "DE" else 2 * np.pi * EPH[star][1] / 3.16e-4 / 365.25
    ph = 2 * np.pi * ep * EPH[star][1] / (year * 365.25)
    orb = abs(slope) / abs(bend(ep) @ np.exp(1j * ph))
    gyro = (2 * np.pi / p) ** (5 / 3) * (G * sun / 299792458**3) ** (5 / 3)
    gr = -192 * np.pi / 5 * gyro * m1 * m2 / (m1 + m2) ** (1 / 3)
    return np.array([a / 6.957e8, f * 1e6, f * J / 3, K, np.pi * K / p, orb, gr])


def ground_test():
    d = table()
    a = d[(d.star == "DE") & (d.paper == "Pulley22")]
    e = a.epoch.to_numpy()

    def linear(use, floor=8.0):
        t = a.time.to_numpy()[use]
        X = np.c_[np.ones(len(t)), (e[use] - 17700) / 1000]
        w = 1 / (a.err_s.to_numpy()[use] ** 2 + floor**2)
        iv = np.linalg.inv(X.T @ (X * w[:, None]))
        b = iv @ (X.T @ (t * w))
        v = np.array([1, 3.16434])
        return np.array([b[1], v @ b, np.sqrt(v @ iv @ v), np.std(t - X @ b)])

    seasons = np.digitize(e, [17200, 18500])
    group = np.array([linear(seasons != j) for j in range(3)])
    ground = linear(seasons >= 0)
    print(
        "ground DE slope & S76 forecast, formal, rms",
        ground.round(2),
        "leave-year ranges",
        np.round([group.min(axis=0), group.max(axis=0)], 2),
        "jack",
        np.round(group.std(axis=0) * np.sqrt(2), 2),
    )
    # Fit differences directly to the red-marker trend without claiming a
    # reconstruction of the inaccessible supplement. Keep one median per
    # 300-cycle interval and leave out one bin at a time.
    t = np.loadtxt(ROOT / "trend.csv", delimiter=",")
    recent = t[t[:, 0] >= 27200]
    xs = np.floor((recent[:, 0] - 27200) / 300)
    med = np.array([np.median(recent[xs == i], axis=0) for i in np.unique(xs)])

    def rate(a):
        y = a[:, 1] + earlier("RR", a[:, 0])
        return np.polyfit(a[:, 0] / 1000, y, 1)[0]

    loo = [rate(np.delete(med, i, axis=0)) for i in range(len(med))]
    print(
        "RR plotted marker clusters, bins, inferred pace, deletions",
        len(recent),
        len(med),
        np.round([rate(med), min(loo), max(loo)], 2),
    )
    return ground, group, rate(med)


def sensitivities(star, r):
    ep, obs, s, dp, se, _, _ = summary(star, r, False)
    if star == "RR":
        s[2] = max(s[2], abs(r["RR97q"]["time"] - r["RR97"]["time"]))
    # Adverse stress. Promote absolute calibration floor from common to
    # independent, and take the observed QLP discrepancy for S97.
    err = np.linalg.norm(bend(ep) * np.hypot(1.5, s))
    print("independent clock + QLP stress (ms)", star, round(err, 3))
    return err


def earlier104(ep):
    # Existing measurement of the same photons, held at the cycles used here.
    # https://github.com/EricHe98/astronomy-research/blob/2616902460b4ee11d142ea30b1247f877aa27bce/investigations/de-cvn/README.md
    c = bend(ep)
    a = c @ [-230.7, -287.6, -356.2]
    b = c @ [-235.0, -293.4, -364.7]
    s = np.linalg.norm(c * np.array([4.3, 5.9, 8.4]))
    return a, b, s


def compare104(r):
    ep = np.array([r[k]["epoch"] for k in ["DE16", "DE49", "DE76"]])
    a, b, s = earlier104(ep)
    print(
        "same data #104 primary, curved, propagated scale (ms)", np.round([a, b, s], 3)
    )
    np.testing.assert_allclose([a, b, s], [-11.275, -12.017, 6.996], atol=0.01)
    d = table()
    tri = d[d.paper == "TUG26"]
    np.testing.assert_allclose(tri.time, [-342.765, -347.13, -371.485], atol=0.002)
    print(
        "TUG vs local S49–S76 slope (s)",
        np.round(
            tri.time.values
            - np.polyval(
                np.polyfit(ep[1:], [r[k]["time"] for k in ["DE49", "DE76"]], 1),
                tri.epoch.values,
            ),
            2,
        ),
    )
