"""Rebuild profiles, competing predictions and controls without network or cache."""

import argparse
import hashlib
from pathlib import Path

import numpy as np

from assess import show, trial
from detectors import direct
from inject import artificial, transfer
from patterns import (
    ANGLE,
    BANDS,
    MAIN,
    SHELLS,
    USE,
    data,
    fine,
    frozen,
    masks,
    match,
    motion,
    path,
    profiles,
    summary,
)


def close(a, b, atol=1.0e-5):
    np.testing.assert_allclose(a, b, rtol=0, atol=atol)


def inputs():
    out = []
    for name, digest in [
        ("2022", "80555602ada38b5577e24d3bc82d99eedbb6f665a9c60cf19a45772d4ab94452"),
        ("2023", "bb89577e99c591a37e414574d074f7646d429739c6d19240fb74e234a26965f8"),
        (
            "forecast",
            "a41cd82e0d44bfeed483d4a1bab03c62e0025042d1f26b096af1593c72f4c37e",
        ),
    ]:
        p = Path(name + ".npz")
        assert hashlib.sha256(p.read_bytes()).hexdigest() == digest
        with np.load(p) as z:
            out.append(dict(z))
    x, y, f = out
    for k, v in frozen(x).items():
        close(v, f[k], 1e-7)
    for z, counts in zip((x, y), ([76, 64, 7], [73, 61, 8]), strict=True):
        for band, count in zip(BANDS, counts, strict=True):
            im, m, stars = data(z, band)
            assert im.shape == (2, 821, 201) and stars.shape == (186, 2)
            assert m[5] == count == sum(z[band + "_ties"][:, -1])
            assert abs(m[1] % 60 - m[2]) < 0.2
    return x, y, f


def stress(x, y, f, a, b):
    """Retrospective alternatives. Never move the primary mask or rescore its gate."""
    t = f["trace"][MAIN]
    shift = a["shift"]
    u, v = a["left"][MAIN], a["right"][MAIN]
    common = USE & np.isfinite(u + v).all(0)
    assert common.sum() == 92
    print(
        "common angles",
        common.sum(),
        summary(match(np.where(common, u, np.nan), np.where(common, v, np.nan))).round(
            4
        ),
    )

    def pair(tr, ex=0):
        left, right = [
            profiles(z, BANDS[0], tr, s, extra=ex)[2] for z, s in [(x, 0), (y, shift)]
        ]
        return summary(match(left, right))

    mid = 1.74 + (SHELLS[MAIN, None] - 1) * 2.67
    shared = mid * np.median(t / mid, axis=0)
    print(
        "shared shape",
        pair(shared).round(4),
        "circular",
        pair(mid + np.zeros_like(t)).round(4),
    )
    print("without 10", summary(a["table"][:-1, :-1]).round(4))
    for l, r, gap in [(a, b, 0.6126), (b, a, 0.6187)]:
        m = l["keep"] & r["keep"]
        close(summary(match(l["left"][m], r["right"][m]))[2:], [gap, 5], 0.0001)
        print(
            "different bands and visits",
            SHELLS[m],
            summary(match(l["left"][m], r["right"][m])).round(4),
        )
    print("repeat ratio deletions")
    for m in (a["table"], b["table"]):
        vals = []
        for i in range(len(m)):
            k = np.arange(len(m)) != i
            same, other = summary(m[k][:, k])[:2]
            vals.append(other / same)
        print(np.round([min(vals), max(vals)], 4))
    ok = np.ones_like(t, bool)
    ok[-1] &= abs(ANGLE - 224.7) > 2
    cut = [profiles(z, BANDS[0], t, s) for z, s in [(x, 0), (y, shift)]]
    # Retrospective localization of the matches. Preserve all seven labels.
    for low, high, expect in [
        (205, 220, [0.919, 0.156, 7]),
        (225, 235, [0.425, 0.014, 3]),
        (211, 232, [0.644, 0.124, 6]),
    ]:
        ix = (ANGLE >= low) & (ANGLE <= high)
        m = []
        for l in u:
            row = []
            for r in v:
                valid = ix & np.isfinite(l + r)
                assert valid.sum() > 0.35 * ix.sum()
                row.append(np.corrcoef(l[valid], r[valid])[0, 1])
            m.append(row)
        score = summary(np.array(m))
        print("PA subset", low, high, score)
        close(score[[0, 1, 3]], expect, 0.001)
    clipped = np.isclose(abs(t - mid), 1.068, rtol=0, atol=1e-6)
    close(clipped[:, USE].sum(1), [16, 13, 16, 28, 21, 26, 33])
    orientation = data(y, BANDS[0])[1][1] + 90
    for i, expected in [(0, [226.6, 10.3]), (1, [225.6, 9.4])]:
        j = np.flatnonzero((ANGLE > orientation) & np.isfinite(v[i]))[0]
        print(
            "first retained above spike PA",
            i + 4,
            ANGLE[j],
            100 * u[i, j],
            100 * v[i, j],
        )
        close([ANGLE[j], 100 * v[i, j]], expected, 0.06)
    g, c = motion(
        data(x, BANDS[0])[0][0],
        data(y, BANDS[0])[0][0],
        t,
        cut[0][1],
        cut[1][1],
        remove_profile=True,
    )
    print("radial means removed", np.median(c, axis=1)[[8, 15]], g[c.argmax(0)])
    close(np.median(c, axis=1)[[8, 15]], [-0.04559, 0.97345], 0.0001)
    close(g[c.argmax(0)], [0.35, 0.40, 0.35, 0.35, 0.35, 0.4, 0])
    mask = np.logical_and.reduce([item[1].all(0) for item in cut])
    p, q = [
        fine(bright, np.broadcast_to(mask, bright.shape), t + s, 0)
        for (bright, _mask, _), s in zip(cut, [0, shift])
    ]
    print("fixed common mask", summary(match(p, q)))
    close(summary(match(p, q)), [0.93818, 0.21208, 0.72610, 7])
    p, q = [
        fine(bright, mask & ok, t + s, 0)
        for (bright, mask, _), s in zip(cut, [0, shift])
    ]
    grid, c = motion(
        data(x, BANDS[0])[0][0],
        data(y, BANDS[0])[0][0],
        t,
        cut[0][1] & ok,
        cut[1][1] & ok,
    )
    close([match(p, q)[-1, -1], grid[c[:, -1].argmax()]], [0.94395, 0.35])
    print(
        "excise stationary",
        summary(match(p, q)).round(4),
        match(p, q)[-1, -1],
        grid[c[:, -1].argmax()],
        c[[8, 15], -1],
    )
    # Control at fixed PA offsets with no wrapping between the sector edges.
    offsets = np.arange(-25, 26) * 0.2
    scores = []
    for j in range(-25, 26):
        rot = np.roll(v, j, axis=1)
        if j < 0:
            rot[:, j:] = np.nan
        if j > 0:
            rot[:, :j] = np.nan
        scores.append(summary(match(u, rot)))
    scores = np.asarray(scores)
    print("rotated profiles, step 1 degree", np.round(scores[::5].T, 3))
    print(
        "angles of maximum same, different, gap",
        offsets[np.nanargmax(scores[:, :3], axis=0)],
    )
    print("actual angle,frac", np.nanmax(scores[:, :3], axis=0))
    print("frozen zero-displacement", summary(match(u, profiles(y, BANDS[0], t, 0)[2])))
    close(np.nanmax(scores[:, :3], axis=0), [0.72852, 0.15627, 0.60105])
    for test in (a, b):
        r = transfer(test["left"][test["keep"]], test["right"][test["keep"]])
        print(
            "cross-flank pairs, fitted, unaligned, predicted",
            len(r),
            r.mean(0)[:3].round(4),
        )
        if test is a:
            assert len(r) == 83
            close(r.mean(0)[:3], [0.65148, 0.07217, -0.03762])


def detector_check(x, y):
    """Retrospective independent traces, per-dither footprints and injected skies."""
    name = Path("detector.npz")
    assert (
        hashlib.sha256(name.read_bytes()).hexdigest()
        == "329a1b7c8c4c3fee05c0e48f0921ecfa290d18ed4bb60fafcd288a7aa29c10c5"
    )
    with np.load(name) as z:
        q = dict(z)
    assert len(np.unique(q["names"])) == len(np.unique(q["sha"])) == 24
    assert q["support"].shape == (2, 12, 3, 7, 201)
    assert np.all((q["support"] >= 0) & (q["support"] <= 1))
    for j, v in enumerate((x, y)):
        tr = path(v, 0.371 * j)[MAIN]
        close(tr, q["trace"][j])
        _, meta, stars = data(v, BANDS[0])
        np.testing.assert_array_equal(masks(tr, meta, stars, 0), q["valid"][j])
    for minimum, expected in [
        (1, ([0.72028, 0.12554, 0.59473, 6], [-0.00157, 0.77906], 108, 0.33151)),
        (2, ([0.73730, 0.12854, 0.60876, 7], [-0.00226, 0.76742], 102, 0.438)),
    ]:
        profiles = [direct(q, j, minimum=minimum) for j in (0, 1)]
        m = match(*profiles)
        assert np.isfinite(m).all()
        n = (np.isfinite(profiles[0] + profiles[1]) & USE).sum(1)
        assert n.min() >= 0.6 * USE.sum() and n[1] == expected[2]
        close(summary(m), expected[0])
        close(m[1, 1], expected[3], atol=0.001)
        close(m[1, 4], 0.386, atol=0.001)
        print(
            "detector minimum weight",
            minimum,
            "samples",
            n,
            "summary",
            summary(m).round(4),
            "shell 5 vs 5/8",
            m[1, [1, 4]],
        )
        for i, exp in enumerate(expected[1]):
            z = match(*[direct(q, j, minimum=minimum, model=i) for j in (0, 1)])
            close(summary(z)[2], exp)
            print("detector injection", ("shared", "distinct")[i], summary(z).round(4))
    for j, k in [(0, 0), (1, 1), (0, 1), (1, 0)]:
        z = match(direct(q, 0, j), direct(q, 1, k))
        print("odd/even exposure subsets", j, k, summary(z).round(4))
        assert (
            np.isfinite(z).all() and summary(z)[3] == 7 and 0.57 < summary(z)[2] < 0.66
        )


def simulations(x, y, observed):
    for later, medians, maxima in [
        (None, [0.104, 0.684, 0.489, 0.364, 0.221, 0.057], [0.42507, 0.31854]),
        (y, [0.324, 0.810, 0.629, 0.464, 0.287, 0.105], [0.40896, 0.22110]),
    ]:
        print(
            "2022 relocated background"
            if later is None
            else "two visits, fixed background",
            flush=True,
        )
        h = artificial(x, later=later)
        gaps = h[:, 3].reshape(6, 128)
        close(np.median(gaps, 1), medians, 0.0006)
        close(gaps.max(1)[[0, -1]], maxima)
        assert observed > max(gaps[0].max(), gaps[-1].max())
        for frac, g in zip(np.unique(h[:, 0]), gaps, strict=True):
            print(
                frac,
                np.round([np.median(g), np.max(g)], 5),
                "at least observed",
                sum(g >= observed),
                flush=True,
            )
    for w, expected in [
        (0.0, [0.002, 0.451]),
        (0.5, [0.504]),
        (1.0, [0.467]),
        (2.0, [0.329]),
    ]:
        h = artificial(
            x,
            later=y,
            wander=w,
            fractions=(0.0, 1.0) if w == 0 else (1.0,),
            transfer_test=True,
        )
        for k, mu in zip(np.unique(h[:, 0]), expected, strict=True):
            a = h[h[:, 0] == k]
            close(np.median(a[:, 7]), mu, 0.0006)
            print(
                "rotation scatter",
                w,
                "shared",
                k,
                "median gap/fit/before/after",
                np.round(np.median(a[:, [3, 5, 6, 7]], axis=0), 4),
                "at or below measured transfer",
                sum(a[:, 7] <= -0.03761636),
                flush=True,
            )


def main(audit):
    x, y, f = inputs()
    close(np.median(np.diff(f["trace"][MAIN, 100])), 2.66038)
    a, b, c = [trial(x, y, f, band) for band in BANDS]
    for j, r in enumerate((a, b, c)):
        print(BANDS[j])
        show(r)
        print("3-16 coverage counts, radial peaks")
        print(
            np.sum(USE & np.isfinite(r["left"] + r["right"]), axis=1),
            r["grid"][r["raw"].argmax(0)],
        )
        if j < 2:
            o = trial(x, y, f, BANDS[j], opp=True)
            print("opposite sector")
            show(o, False)
            d = r["table"] - o["table"]
            vals = []
            for k in range(len(d)):
                sel = np.arange(len(d)) != k
                vals.append(summary(d[sel][:, sel])[2])
            print(
                "difference vs opposite sector, delete-one range",
                np.round([min(vals), max(vals)], 4),
            )
            assert min(vals) > 0
            close(o["scores"][2], [0.37961, 0.20423][j])
    close(
        a["scores"], [0.72852, 0.12747, 0.60105, 6, 1 / 5040, 0.58061, 0.63254, 0.15149]
    )
    close(
        b["scores"], [0.85923, 0.20206, 0.65716, 5, 1 / 120, 0.56116, 0.72300, 0.25751]
    )
    close(a["numbers"], np.arange(4, 11))
    close(b["numbers"], np.arange(6, 11))
    assert len(c["numbers"]) == 4 and "scores" not in c
    close(summary(c["table"])[3], 3)
    close(a["max_at"], [0.35, 0.40, 0.35, 0.35, 0.35, 0.40, 0.05])
    assert a["numbers"][a["table"][1].argmax()] == 8
    close(a["years"], 1.11798)
    for r in (a, b):
        peak = r["move"].argmax()
        assert abs(r["grid"][peak] / r["years"] - 0.33) < 0.09
        assert r["move"][peak] > r["move"][8]
    for kwargs, gap in [
        ({"wide": True}, 0.61116),
        ({"target": 1.1}, 0.52743),
        ({"extra": 0.2}, 0.66152),
    ]:
        res = trial(x, y, f, **kwargs)
        print(kwargs, res["numbers"], res["scores"].round(5))
        close(res["scores"][2], gap)
    stress(x, y, f, a, b)
    detector_check(x, y)
    if audit:
        simulations(x, y, a["scores"][2])
    print("WR 140 replay passed" + (" with injection audit" if audit else ""))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--audit", action="store_true")
    main(p.parse_args().audit)
