"""Run blind benchmark first, then compare it with its imaged orbit."""

import numpy as np
from orbit import (
    BENCH,
    CUT,
    H23,
    HOST,
    YR,
    assess,
    bend,
    designs,
    load,
    plate,
    predict,
    remove,
    rss,
    scale,
    validate_reference,
    visits,
)


def eligible(d):
    n = (d.mjd < CUT).sum()
    return len(d) >= 20 and min(n, len(d) - n) >= 5


def calibration(q):
    # The benchmark pass has no dependence on the target.
    bench = visits(q[q.source_id == BENCH])
    a, delta = bend(bench)
    print("free acceleration (east, north), RSS improvement", a, delta)
    expect, k, s, px = validate_reference(bench)
    print("forecast", expect, "scale, residual MAD and parallax", k, s, px)
    controls = {key: visits(d) for key, d in q.groupby("source_id") if key != BENCH}
    assert len(controls) == 64 and HOST not in controls
    ok = {i: d for i, d in controls.items() if eligible(d)}
    print(
        "tested",
        len(ok),
        "excluded",
        [
            (i, len(d), int((d.mjd < CUT).sum()))
            for i, d in controls.items()
            if i not in ok
        ],
    )
    scat = np.array([scale(remove(plate(d), d.al.to_numpy())) for d in ok.values()])
    floor = max(0.10, np.median(scat))
    print(
        "control visits",
        sum(map(len, ok.values())),
        "MAD quantiles",
        np.percentile(scat, [10, 50, 90]),
        "floor",
        floor,
    )
    assert k > 0.70 and k < 1.30 and a @ expect > 0 and delta / floor**2 > 25

    def test(d, signal):
        b, c = designs(d).T
        y = d.al.to_numpy() + signal(b, c, d)
        gain, scale_c, *_ = assess(d, y, floor)
        forecasts = predict(d, y)
        wins = rss(forecasts[:, 3]) < rss(forecasts[:, 1])
        blocks = np.floor((d.mjd - 56658.0) / (0.5 * YR)).astype(int)
        scales = [
            assess(d[blocks != j], y[blocks != j], floor)[1] for j in np.unique(blocks)
        ]
        return gain, scale_c, wins, min(scales)

    jobs = {
        "native": lambda b, c, d: 0,
        "B only": lambda b, c, d: b,
        "half c": lambda b, c, d: b + 0.5 * c,
        "B+c": lambda b, c, d: b + c,
        "older orbit": lambda b, c, d: designs(d, H23).sum(axis=1),
    }
    results = {}
    for name, model in jobs.items():
        a = np.array([test(d, model) for d in ok.values()])
        results[name] = a
    print("95th percentile B-only", np.percentile(results["B only"][:, 0], 95))
    for name, a in results.items():
        gains, ks, late, lowest = a.T
        passed = (
            (gains >= 25)
            & (gains > np.percentile(results["B only"][:, 0], 95))
            & (late > 0)
            & (lowest > 0)
        )
        print(
            name,
            "fixed wins",
            sum(gains >= 25),
            "late wins",
            sum(late > 0),
            "all",
            sum(passed),
            "k 16/50/84",
            np.percentile(ks, [16, 50, 84]),
        )
    return floor, results


if __name__ == "__main__":
    calibration(load("controls"))
