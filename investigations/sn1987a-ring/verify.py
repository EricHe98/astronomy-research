"""Offline checks from reduced maps and sector spectra. No network or data cache."""

import csv
import sys

import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d

from arc import aperture, epochs, ratio
from calibrate import inject
from ring import agg, band, change, load, pairs

LABELS = [
    "NIRSpec M 2022",
    "NIRSpec H 2024",
    "MIRI 2022",
    "MIRI 2023",
    "NIRSpec M 2025",
    "NIRSpec H 2025",
    "MIRI 2025",
]


def lines():
    with np.load("lines.npz") as q:
        return [
            {k.split("_", 1)[1]: q[k] for k in q.files if k.startswith(str(i) + "_")}
            for i in range(7)
        ]


def windows(v):
    return np.array([(v >= 1200) & (v < 3500), abs(v) < 600, (v <= -1200) & (v > -3500)])


def totals(o, label="arc"):
    return windows(o["v"]) @ o[label].astype(float)


def peak(o):
    v = o["v"]
    y = gaussian_filter1d(o["arc"][:, 6], 160 / np.diff(v).mean())
    return v[windows(v)[0]][np.argmax(y[windows(v)[0]])]


def stress(a, b, report=True):
    x, y = totals(a), totals(b)
    red = x[0, 6]
    late = y[0, 6]
    empirical = max(abs(np.delete((y - x)[0], 6)).max(), abs((y - x)[2]).max())

    def limits(sl):
        early = a["shift"][sl, 0, 6]
        end = b["shift"][sl, 0, 6]
        return np.array(
            [
                0.9 * end.min() / (1.1 * early.max()),
                1.1 * end.max() / (0.9 * early.min()),
                0.9 * end.min() - 1.1 * early.max() - empirical,
            ]
        )

    if report:
        print(
            "ratio, core ratio, other/blue floor, Δ",
            np.round([late / red, y[1, 6] / x[1, 6], empirical, late - red], 3),
            "50 and 100 mas x calibration, lo hi net",
            limits(slice(8)).round(2),
            limits(slice(8, None)).round(2),
        )
        for key in ["continuum", "step", "blur", "wave"]:
            print(
                key,
                np.round(
                    (b[key] / a[key])[..., 0, 6] if key != "wave" else (b[key] / a[key])[..., 6],
                    3,
                ),
            )
    return limits(slice(8))


def ages():
    """Use each cube's own UTC start and the approximate explosion date."""
    with open("sources.csv", newline="") as f:
        times = [
            row["utc_date"] for row in csv.DictReader(f) if row["product"].endswith("_s3d.fits")
        ]
    assert len(times) == len(LABELS)
    return (np.array(times, dtype="datetime64[ms]") - np.datetime64("1987-02-23")) / np.timedelta64(
        1, "D"
    )


def extract_red(o, scale=1.0, shift=(0.0, 0.0), full=False):
    """Sum flux, radial-velocity moment and an extra-blurred control in a sky aperture."""
    red, valid = o["red_flux"], o["valid"]
    lo, hi = (0.0, 1.3) if full else (0.68 * scale, 1.08 * scale)
    w = aperture(o["m"], o["xy"], red.shape, o["offset"] + shift, lo, hi)
    weight = w.sum(axis=0) if full else w[6]
    assert np.all(valid.ravel()[weight > 0])
    blurred = gaussian_filter(red * valid, 0.60) / np.maximum(
        gaussian_filter(valid.astype(float), 0.60), 0.01
    )
    return np.stack([red, o["red_moment"], blurred]).reshape(3, -1) @ weight


def pointing(obs, full):
    """Unregistered WCS apertures, common shifts and conservative continuum checks."""
    raw, aligned = [], []
    for o in obs:
        y, x = np.indices(o["red_flux"].shape)
        xy = o["m"] @ (np.stack([x.ravel(), y.ravel()]) - o["xy"][:, None])
        for dest, zero in [(raw, np.zeros(2)), (aligned, o["offset"])]:
            sel = np.linalg.norm(xy - zero[:, None], axis=0) <= 1.30
            assert o["valid"].ravel()[sel].all()
            dest.append(o["red_flux"].astype(float).ravel()[sel].sum())
    print("1.30 arcsec sky circle, raw WCS and aligned", np.round([raw, aligned], 3))
    np.testing.assert_allclose(
        np.array(raw)[[0, 4, 2, 6]], [26.866, 60.376, 51.467, 117.2], atol=0.002
    )
    np.testing.assert_allclose(
        np.array(aligned)[[0, 4, 2, 6]], [26.739, 60.093, 52.168, 117.38], atol=0.002
    )
    from ring import profile, R, M

    ref = min(band(load(), 625), key=lambda r: abs(r["time"] - 59828))
    radii = R[profile(ref["scene"]).argmax(1)]
    az = np.pi * (np.arange(24) + 0.5) / 12
    fit = np.linalg.lstsq(
        np.stack([np.cos(az), np.sin(az), np.ones_like(az)], 1), radii, rcond=None
    )[0]
    np.testing.assert_allclose(M @ fit[:2], [16.04, 5.42], atol=0.02)
    print("HST radial first harmonic, west/north mas", M @ fit[:2])
    for i, j in [(0, 4), (1, 5), (2, 6), (3, 6)]:
        a, b = obs[i], obs[j]
        v = a["v"]
        np.testing.assert_allclose(b["v"], v)
        change = (b["arc"][:, 6] - a["arc"][:, 6]).astype(float)
        # Treat each sideband RMS as coherent across the whole fast interval.
        red = windows(v)[0]
        floor = red.sum() * max(
            np.sqrt(np.mean(change[(v * sign >= 4050) & (v * sign < 5000)] ** 2))
            for sign in (-1, 1)
        )
        print(
            "sideband floor, opposite blue sector increase",
            round(floor, 3),
            round((totals(b) - totals(a))[2, 2], 3),
        )
        assert abs(floor - [0.236, 0.220, 0.649, 1.088][i]) < 0.002
        if not full:
            continue
        trials = []
        for o in (a, b):
            # Include the center and the 50/100 mas directions from the original reduction.
            trials.append(
                [totals(o)[0, 6], *o["shift"][:, 0, 6]] + [
                    extract_red(o, shift=radius * np.array([np.cos(t), np.sin(t)]))[0]
                    for radius in [0.15, 0.20]
                    for t in np.arange(8) * np.pi / 4
                ]
            )
        lo = 0.9 * min(trials[1]) / (1.1 * max(trials[0]))
        hi = 1.1 * max(trials[1]) / (0.9 * min(trials[0]))
        assert abs(lo - [0.839, 0.556, 0.764, 0.645][i]) < 0.002
        print(i, j, "200 mas arc range", round(lo, 3), round(hi, 3))


def transport(obs, audit=False):
    """Retrospective. Can radial expansion move enough pre-existing flux into the arc?"""
    days = ages()
    arc = np.array([extract_red(o) for o in obs])
    whole = np.array([extract_red(o, full=True)[0] for o in obs])
    shifts = []
    for i, o in enumerate(obs):
        k = windows(o["v"])[0]
        target = o["arc"][k, 6].astype(float)
        np.testing.assert_allclose(arc[i, :2], [target.sum(), target @ o["v"][k]], rtol=1e-6)
        if audit:
            variants = np.array(
                [
                    extract_red(o, shift=0.10 * np.array([np.cos(t), np.sin(t)]))
                    for t in np.arange(8) * np.pi / 4
                ]
            )
            np.testing.assert_allclose(variants[:, 0], o["shift"][8:, 0, 6], rtol=1e-6)
            vel = variants[:, 1] / variants[:, 0]
            shifts.append((vel.min(), vel.max()))
    results = {}
    for i, j in [(0, 4), (1, 5), (2, 6), (3, 6)]:
        # Pull the 2025 boundaries back in angle. Integrated light is conserved
        # in this null, so the rise in area cancels the surface brightness fall.
        growth = days[j] / days[i]
        pred = extract_red(obs[i], 1 / growth)
        forward = extract_red(obs[j], growth)
        diff = arc[j] - arc[i]
        extra_v = diff[1] / diff[0]
        print(
            f"{LABELS[i]} age ratio {growth:.4f}, expansion alone {pred[0]:.2f}, "
            f"observed {arc[j, 0]:.2f}, observed / predicted {arc[j, 0] / pred[0]:.2f}, "
            f"extra blur {arc[j, 2] / pred[2]:.2f}, forward {forward[0] / arc[i, 0]:.2f}, "
            f"added light {extra_v:+.0f} km/s"
        )
        print(
            f"all azimuths to 1.30 arcsec {whole[i]:.2f} to {whole[j]:.2f}, "
            f"ratio {whole[j] / whole[i]:.2f}"
        )
        if audit:
            print(
                "centroids, extremes with independent 100 mas shifts",
                np.round(
                    [
                        arc[i, 1] / arc[i, 0],
                        arc[j, 1] / arc[j, 0],
                        *shifts[i],
                        *shifts[j],
                    ],
                    1,
                ),
            )
        results[i] = (pred[0], whole[j] / whole[i], extra_v)
        assert forward[0] > arc[i, 0] and arc[j, 2] > pred[2]
        assert 2150 < extra_v < 2350
    np.testing.assert_allclose(
        list(results.values()),
        [
            [13.563, 2.256, 2272.345],
            [21.174, 1.627, 2251.205],
            [24.011, 2.208, 2247.128],
            [31.641, 1.596, 2212.615],
        ],
        rtol=0,
        atol=0.002,
    )


def audit_lines(obs):
    ref = [
        [13.69, 8.64, 16.58, 20.65],
        [21.46, 7.52, 25.34, 31.33],
        [23.81, 0.85, 32.65, 49.40],
        [31.72, 0.71, 44.09, 61.73],
        [38.59, 6.47, 44.89, 52.88],
        [39.03, 6.72, 45.59, 54.69],
        [53.61, 0.84, 76.49, 103.55],
    ]
    for n, o, want in zip(LABELS, obs, ref, strict=True):
        assert all(o[k + "_cover"].min() > 0.999 for k in ("arc", "wide", "half"))
        assert o["registration"] > 0.85
        x = totals(o)
        vals = [*x[:2, 6], totals(o, "wide")[0, 6], totals(o, "half")[0, 4:].sum()]
        print(n, np.round(vals, 3), round(peak(o)), round(float(o["registration"]), 3))
        np.testing.assert_allclose(vals, want, atol=0.012, rtol=0)
        assert x[0].argmax() == 6 and 2000 < peak(o) < 2400
        assert abs(o["step"][0, 6] / x[0, 6] - 1) < 0.01
        if "wideband" in o:
            _lam, f, c, t = o["wideband"]
            assert c.min() > 0.999
            print(
                "synthetic µJy, red contribution",
                round(np.average(f, weights=t), 2),
                round(np.sum(o["arc"][:, 6] * windows(o["v"])[0] * o["microJy"]), 2),
            )
    for i, j in [(0, 4), (1, 5), (2, 6), (3, 6)]:
        a, b = obs[i], obs[j]
        bounds = stress(a, b)
        assert bounds[0] > 1 and bounds[2] > 0
        assert totals(b)[0, 6] / totals(a)[0, 6] > 1.2
        if i < 2:
            assert totals(b)[1, 6] < totals(a)[1, 6]
        assert np.min(b["wave"][..., 6] / a["wave"][..., 6]) > 1.5
        assert totals(b, "half")[0, 4:].sum() > totals(a, "half")[0, 4:].sum()
    factor = 4 * np.pi * (49600 * 3.085677581e16) ** 2 * 1e-19 / 3.828e26
    print(
        "apparent red luminosities Lsun",
        np.round([totals(obs[i])[0, 6] * factor for i in [0, 4, 2, 6]], 4),
    )


def imaging(data, full):
    assert len(data) == 37
    cal = [r for r in band(data, 625) if r["time"] < 60000]
    assert len(cal) == 10
    rate = np.polyfit(
        [(r["time"] - cal[0]["time"]) / 365.25 for r in cal],
        [agg(change(cal[0], b)) for b in cal],
        1,
    )[0]
    print("Hubble early slope", rate)
    assert abs(rate - 2.211) < 0.01
    for k, expected in [
        (150, 1.356),
        (356, 0.816),
        (200, 0.994),
        (444, 0.786),
        (625, 0.973),
        (657, 0.862),
    ]:
        a, *later = epochs(data, k)
        q = ratio(a, later[-1])
        assert abs(q[6] - expected) < 0.001
        print(k, "SW and other arcs", q.round(3), "rank", 1 + sum(q > q[6]))
        if full:
            for b in later:
                d = change(a, b)
                print(
                    "MJD",
                    round(b["time"], 1),
                    "arc",
                    ratio(a, b).round(3),
                    "radial sectors",
                    d.round(1),
                    "aggregate",
                    round(agg(d), 2),
                )
            print(
                "all overlapping windows, rank",
                1 + sum(np.sum(ratio(a, later[-1], start=i) > q[6]) for i in range(3)),
            )
            print(
                "no matching, narrower, alternate center",
                np.round(
                    [
                        agg(change(a, later[-1], False)),
                        agg(change(a, later[-1], lo=680, hi=1040)),
                        agg(change(a, later[-1], xy=(20, -20))),
                    ],
                    2,
                ),
            )
            if k < 500:
                print("repeat", agg(change(*later)))

    def diff(k):
        a, b, c = epochs(data, k)
        return np.array([change(a, t) for t in [b, c]])

    for k, l in [(356, 150), (444, 200)]:
        p, q = diff(k), diff(l)
        for i, j in zip(p, q):
            print(k, l, "differential", round(agg(i) - agg(j), 2))
            if full:
                print(
                    "drop three consecutive diameters",
                    [
                        round(
                            np.median(np.delete(pairs(i), s)) - np.median(np.delete(pairs(j), s)),
                            1,
                        )
                        for s in np.arange(12).reshape(4, 3)
                    ],
                )
            assert agg(i) - agg(j) < 15
    a = np.loadtxt("native.csv", delimiter=",")
    assert a.shape == (30, 21) and min(a[:, 0]) >= 3
    native = np.median(a[:27].reshape(3, 9, -1), axis=1)
    print("native SW, ref 0 vs mosaic", native[:, [9, 11]], a[27:, [9, 11]])
    np.testing.assert_allclose(native[:, 9], [53.75, 57.65, 57.36], atol=0.02)
    assert np.max(np.abs(native[:, 11] / native[0, 11] - 1)) < 0.01
    if full:
        print("native all arcs", native[:, 3:11].round(3))
        print("all anchors", native[:, 11:].round(2))
        x = inject()
        print("injection percentiles", np.percentile(x, [5, 50, 95], axis=0))
        assert (np.sum(x >= 15, axis=0) == [0, 0, 100]).all()


if __name__ == "__main__":
    from tracers import report

    with np.load("tracers.npz") as data:
        report(dict(data), "--audit" in sys.argv)
    obs = lines()
    audit_lines(obs)
    pointing(obs, "--audit" in sys.argv)
    transport(obs, "--audit" in sys.argv)
    imaging(load(), "--audit" in sys.argv)
    print(
        "PASS — seven primary and three additional spectroscopy cubes, 37 images and 27 individual F150W exposures"
    )
