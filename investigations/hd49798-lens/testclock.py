"""Sector-level scores against real off-conjunction controls."""

import numpy as np

from pulse import T0, P, W, combine, events, fit


def offsets():
    x = np.arange(200) / 200
    return x[abs((x + 0.25) % 0.5 - 0.25) > 2 * W / P] * P


def analyze(curves, **kw):
    phases = np.r_[0, offsets()]
    scores = np.array(
        [[fit(curve, T0 + off, **kw) for curve in curves.values()] for off in phases]
    )
    estimates = combine(scores)
    ids = list(curves)
    leave = []
    blocks = []
    for j, (s, curve) in enumerate(curves.items()):
        t = curve[0]
        ev = list(events(t, curve[2]))
        for first, last in [
            (t[0], np.mean(t[[0, -1]])),
            (np.mean(t[[0, -1]]), t[-1] + 1e-6),
        ]:
            drop = [n for n, c, *_rest, ok in ev if ok and first <= c < last]
            if not drop:
                continue
            z = scores[0].copy()
            z[j] = fit(curve, drop=drop, **kw)
            leave.append(combine(z))
            blocks.append((s, drop))
    g = len(leave)
    err = np.sqrt((g - 1) * np.var(leave))
    noise = np.std(estimates[1:], ddof=1)
    rng = np.random.default_rng(186406)
    idx = rng.integers(1, len(scores), (32768, len(ids)))
    sims = combine(scores[idx, np.arange(len(ids))])
    return {
        "scores": scores,
        "amp": estimates[0],
        "null": estimates[1:],
        "phase": phases[1:] / P,
        "blocks": blocks,
        "leave": leave,
        "jack": err,
        "off": noise,
        "noise": max(err, noise),
        "random": sims,
    }


def show(curves, res):
    print(
        "per sector",
        list(curves.keys()),
        res["scores"][0].round(2),
        "off-phase std",
        np.round(res["scores"][1:, :, 0].std(0), 2),
    )
    print(
        "amp, phase, jack, sigma",
        np.round([res["amp"], res["off"], res["jack"], res["amp"] / res["noise"]], 3),
    )
    print(
        "null at or above",
        sum(res["null"] >= res["amp"]),
        len(res["null"]),
        sum(res["random"] >= res["amp"]),
        32768,
        "leave",
        np.round(res["leave"], 2),
    )
    print(
        "phase null summaries",
        np.round(np.percentile(res["null"], [0, 16, 50, 84, 100]), 2),
    )


if __name__ == "__main__":
    import sys

    from obtain import C, curves

    z = {}
    for key in sys.argv[1:]:
        with np.load(C / (key + ".npz")) as d:
            z.update(curves(d, key))
    show(z, analyze(z))
    for kw in [
        {"rot": 0},
        {"rot": 16},
        {"rot": 11, "span": 2},
        {"rot": 11, "order": 2},
        {"rot": 11, "order": 4},
    ]:
        print(kw, np.round([fit(a, **kw)[0] for a in z.values()], 2))
    print("opposite", np.round([fit(a, T0 + P / 2)[0] for a in z.values()], 2))
