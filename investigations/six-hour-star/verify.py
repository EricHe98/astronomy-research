"""Run the recorded tests and the post-forecast challenges without network or cache."""

from pathlib import Path
import argparse, hashlib
import numpy as np
from timing import delaysearch, blind
from model import scrub, table, delaydata, timing, scrambled, campaign
from physics import (
    shoulders,
    jackknife,
    labels,
    mean_pair,
    geometry,
    variants,
    constant,
    edge,
    rivals,
    leakage,
    shifttest,
    alternation,
    direct,
)
from ground import gt, phasefit, clock, counts, gaiapairs

HERE = Path(__file__).resolve().parent
SNAP = HERE / "photometry.npz"
FIELDS = "sector,cycle,secondary,BTJD_center,depth_eps,out_flux_eps,out_semiamp_eps,ratio,cos_projection,sin_projection,wave_phase,h2_ratio,h2_projection,lag_s,before_ratio,after_ratio"


def close(y, target, tol=0.005):
    np.testing.assert_allclose(y, target, atol=tol, rtol=0)


def calibration(data, x):
    print("Benchmark mode and number of good timestamps", data["blind"])
    close(data["blind"], [36.03794, 193793])
    p, r, b, orb, scatter = delaysearch(data["delays"])
    print(
        "Blind delay period, peak strength, shuffles >= peak /2048, fitted P, e, time and scatter",
        p,
        r,
        b,
        orb[[0, 2, 4]],
        scatter,
    )
    assert b == 0 and len(data["delays"]) == 143 and abs(p / 89.27 - 1) < 0.05
    close(orb[[0, 2, 4]], [89.57, 0.545, 144.88], 0.012)
    print("Injected -3,0,1", data["injected"])
    close(data["injected"], [-2.989, 0.009, 1.008])
    p, fast = blind(scrub(x[x[:, 1] < 90]))
    print(
        "Blind early target recovery, orbital days and competing fast periods", p, fast
    )
    close(p, 19.26556, 0.0001)
    assert abs(fast[0] - 0.252527) < 0.0002
    corr = []
    for m, (s, x0, y0) in zip(data["maps"], data["centers"]):
        j, i = np.indices((13, 13))
        sel = np.hypot(i - x0, j - y0) < 1.9
        corr.append(np.corrcoef(m[:, sel])[0, 1])
        assert m[0].argmax() == m[1].argmax(), s
    print("Peak pixels match; aperture map correlations", np.round(corr, 4))
    assert len(corr) == 7 and min(corr) > 0.97


def events(u, write):
    d = table(u)
    path = HERE / "events.csv"
    flank = shoulders(u, d)
    close(flank[:, 1], d[:, 7], 1e-8)
    for l in (0, 1):
        a = flank[(d[:, 2] == l) & np.isfinite(flank).all(axis=1)]
        n = int(np.sum(a[:, 1] < np.minimum(a[:, 0], a[:, 2])))
        print(
            "Both flanks, central minima and medians",
            l,
            len(a),
            n,
            np.median(a, axis=0),
        )
        assert (len(a), n) == [(6, 1), (9, 9)][l]
    print(
        "Sector, year, orbit jackknife scales (front, behind, contrast)", jackknife(d)
    )
    ledger = np.c_[d, flank[:, 0], flank[:, 2]]
    if write:
        np.savetxt(
            path,
            ledger,
            delimiter=",",
            header=FIELDS,
            comments="",
            fmt=["%d"] * 3 + ["%.8f"] * 13,
        )
    assert path.read_text().splitlines()[0] == FIELDS
    close(np.loadtxt(path, delimiter=",", skiprows=1), ledger, 1e-7)
    assert len(d) == 17 and np.sum(d[:, 2]) == 10
    r = d[d[:, 0] >= 94]
    for key, a in [("early", d[d[:, 0] < 94]), ("reserve", r), ("all", d)]:
        print(
            key,
            "A in front / behind",
            mean_pair(a),
            "lags",
            mean_pair(a, 13),
            "2f",
            mean_pair(a, 11),
            "label count",
            labels(a),
        )
    close(mean_pair(r), [1.10380443, 0.62857277], 1e-6)
    close(mean_pair(d), [1.11323517, 0.65260970], 1e-6)
    assert labels(r) == (1, 35) and r[r[:, 2] == 1, 7].max() < r[r[:, 2] == 0, 7].min()
    assert np.subtract(*mean_pair(r)) > 0.2 and mean_pair(r)[1] < 0.85
    print(
        "Retained counts and aperture losses",
        np.unique(u[:, 1], return_counts=True),
        mean_pair(np.column_stack((d, d[:, 4] / d[:, 5])), -1),
    )
    print("Relaxed coverage for excluded centers", edge(u))
    print("Disks: t, impact, remaining wave and peak obscuration", geometry())
    for a in [r, d]:
        models = rivals(u, a)
        print(
            "RMS unchanged, proportional, sidebands, A, B",
            np.sqrt(np.mean((models - a[:, 7]) ** 2, axis=1)),
        )
    print("Eclipse leakage fit, amplitude and additive term", leakage(d))
    print("Half-frequency grid amplitudes", alternation(u).round(3))
    v = variants(u)
    print(
        "Window and aperture ranges, all then reserve",
        v[:, 4:].min(axis=0),
        v[:, 4:].max(axis=0),
    )
    print("Min contrast", np.min(v[:, 4] - v[:, 5]), np.min(v[:, 6] - v[:, 7]))
    assert np.min(v[:, 6] - v[:, 7]) > 0.37
    for ap in (2, 3, 4):
        for w in (0.375, 0.5):
            print("Reserve", ap, w, mean_pair(table(u[u[:, 1] >= 94], ap, w)))
    print(
        "Delete one year",
        np.array([mean_pair(d[campaign(d[:, 0]) != j]) for j in range(4)]),
    )
    for a in [d, r]:
        n, q, h, passes = constant(u, a)
        print(
            "Control windows, quantiles, counts and screen fractions", n, q, h, passes
        )
        assert (h[:2] == 0).all()
    for gap in (1, 0.1):
        a = shifttest(u, d, gap)
        print("Shift both labels, max gap", gap, len(a), a[np.argsort(-a[:, 1])[:3]])


def clocks(x):
    for cut in (x[x[:, 1] < 90], x[x[:, 1] >= 90], x):
        z = delaydata(cut)
        print(
            "Segments, A and C scales and internal errors, constant cost, gains",
            timing(z),
        )
        gains, h, null, recovery = scrambled(z)
        print(
            "Gains A B C D1..5, null exceedances, quantiles and recovery",
            gains,
            h,
            null,
            recovery,
        )
    close(timing(z)[[0, 1, 6, 7, 8, 9]], [66, 1.176, 17.317, -39.291, -33.316, 11.154])
    assert h == 74
    print("Local slopes", timing(z, how="local"), scrambled(z, how="local")[1])
    print("Alternative floors", [scrambled(z, floor=v)[1] for v in (240, 300)])
    for dt in (-2.5, 2.5):
        print("C epoch shift", dt, timing(z, dt=dt)[8:])
    print(
        "Timing amplitude grid",
        np.array(
            [
                [timing(delaydata(x, ap, span))[1] for span in (1.5, 2, 2.5, 3)]
                for ap in (2, 3, 4)
            ]
        ),
    )
    print("Direct flux costs constant A B C D1 D2")
    for m in (0.9, 1, 1.2):
        print(
            m,
            np.round(
                [
                    direct(scrub(x), ab, m)
                    for ab in [
                        (0, 0),
                        (1, 0),
                        (-169 / 181, 0),
                        (0, 1),
                        (0, -1),
                        (0, -2),
                    ]
                ],
                4,
            ),
        )
    for sec in np.unique(x[:, 1]):
        print("Omit", sec, timing(z[z[:, 1] != sec])[[1, 6, 9]])


def external(x, data):
    print("TESS wave phases and quadratic coefficients", clock(x), phasefit(x))
    for name in ("sub_ref", "lean"):
        z = data[name]
        n, q, l, h, a, b = counts(x, z)
        print(
            name,
            "rows, cycles, TESS quadratic / linear scatter, flips, ground gains",
            len(z),
            n,
            q,
            l,
            h,
            a,
            b,
        )
        assert np.array_equal(n, [0, 0, 1, 1])
        close([q, l], [0.002710, 0.106631], 0.00001)
        for step in [40, 60]:
            vals = []
            for lab, width in [(0, None), (0, 0.375), (1, 0.375), (0, 0.5), (1, 0.5)]:
                N, G, v, e, w, _ = gt(x, z, step, width, l=lab)
                vals.append(v[0])
                print(
                    name,
                    step,
                    width,
                    lab,
                    N,
                    G,
                    "in-phase, quadrature and block / season scales",
                    v[:2].round(4),
                    e[:2].round(4),
                    w[:2].round(4),
                )
            if step == 40:
                close(
                    vals[:3],
                    (
                        [0.656, 0.805, -0.232]
                        if name == "sub_ref"
                        else [0.565, 1.085, -0.315]
                    ),
                )
        print("Gaia" if name == "lean" else "Ground check complete")
    g = gaiapairs(x, data["gaia"])
    print("Gaia pairs, same sign, correlation and scale", g)
    close(g, [18, 14, 0.572, 5.656])


def run(write=False):
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    assert (
        hashlib.sha256(SNAP.read_bytes()).hexdigest()
        == "4fbf478adb3de63014455c9f3984312f789506f629f425604290b238aa64d9f7"
    )
    with np.load(SNAP, allow_pickle=False) as data:
        x = data["tess"]
        assert (
            len(x) == 57545 and np.all(np.diff(x[:, 0]) > 0) and len(scrub(x)) == 57533
        )
        calibration(data, x)
        events(scrub(x), write)
        clocks(x)
        external(x, data)
    print(
        "Verified 17 HD 5980 eclipses. The 2025 amplitudes pass. Timing alone leaves the source open."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write-events", action="store_true")
    run(parser.parse_args().write_events)
