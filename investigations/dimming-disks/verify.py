"""Offline checks of both stars, controls, rival models and negative results."""

from hashlib import sha256
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from obtain import ROOT, BENCH, TARGET
from stage import load
from shape import P, calibrate, broadening, track, runs
from tests import test, split, gate
from forecast import loss, motion_forecast
from checks import report
from scaling import (
    exponent,
    mean_angle,
    contrasts,
    repeated,
    local,
    screen_challenge,
    blend,
    point_prediction,
    impostors,
    variables,
)
from mapper import adjust, predict
from polar import stokes, view, grid, stable
from inject import score
from switches import switches

FILE = ROOT / "scans.npz"
NAMES = ["T Cha", "RY Lup"]
PA = [114, 107]


def check(a, b, tol=0.00005):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def evidence(loo=False):
    assert (
        sha256(FILE.read_bytes()).hexdigest()
        == "64add697de6308a31beb5c4539d7197abe9afd1c7fb85b20ab94e93eb2637f3e"
    )
    s, p, a = load(FILE)
    with np.load(FILE, allow_pickle=False) as f:
        e = dict(f)
    fields = [e[f"field{j}"].tolist() for j in [0, 1]]
    ids = sum(fields, [])
    assert len(set(ids)) == 59 and not set(ids) & set(BENCH + TARGET)
    assert set(a.sid) == set(ids + BENCH + TARGET) and s.tid.is_unique
    assert not p.duplicated(["tid", "strip"]).any()
    check(p[P].sum(axis=1), 1, 1e-5)
    d, z = calibrate(s, p, ids, loo)
    assert len(d) == 4510 and len(z) == int(d.n.sum())
    return s, p, a, d, z, e, fields


def calibration(d, z, fields):
    ids = sum(fields, [])
    comp = d[d.sid.isin(ids)]
    assert len(comp) == 4250
    print(
        "Leave-star-out scatter",
        comp.groupby("sid")[["raw", "res"]].std().agg(["median", "max"]),
    )
    print(comp.groupby("cls").res.agg(["size", "median", "std"]))
    df = d[d.sid == BENCH[0]]
    tt = 2000 + (df.mjd.values - 51544.5) / 365.25
    axis = (
        201.61 + (164.05 - 201.61) * (tt - 2014.0679) / (2019.0521 - 2014.0679)
    ).mean() % 180
    aw = d[d.sid == BENCH[1]].dropna(subset=["al"])
    print(
        "DF Tau measured and approximate orbit, AW Per measured",
        broadening(df)[0],
        axis,
        track(aw)[0],
    )
    check([broadening(df)[0], axis, track(aw)[0]], [179.92, 178.18, 86.42], 0.02)
    out = score(d, z, ids)
    tab = out.groupby(["flux", "mas"])["pass"].sum().unstack()
    print("Injection passes at each separation", tab)
    check(tab.sum(axis=1), [1, 70, 160, 193, 207], 0)
    check(tab.loc[0.01], [22, 44, 49, 45], 0)
    assert len(out) == 1180 and out.z.isna().sum() == 50
    v = switches(d, fields)
    print(
        "Real detector switches",
        v.groupby("field").agg({"pass": ["sum", "size"], "z": ["mean", "max"]}),
    )
    assert len(v) == 873 and v.groupby("field")["pass"].sum().tolist() == [1, 1]


def orientation(x, h, pa):
    result = mean_angle(x)
    print("Axis, error, A, error, intercept", result)
    for q in (
        x[x.mag < x.mag.median()],
        x[x.mag >= x.mag.median()],
        x[split(x)],
        x[~split(x)],
    ):
        print("Brightness or time subset", len(q), mean_angle(q)[:4])
    ref = np.array([broadening(q)[:2] for _, q in h.groupby("sid")])
    projected = ref[:, 1] * np.cos(np.deg2rad(2 * (ref[:, 0] - pa)))
    print(
        "Projected, control max, control free max",
        result[2] * np.cos(np.deg2rad(2 * (result[0] - pa))),
        projected.max(),
        ref[:, 1].max(),
    )
    return result


def outside(j, e, x, blocks):
    ids = e[f"obs{j}_id"]
    assert len(ids) == len(set(ids)) == [122, 37][j]
    assert np.sum(e[f"obs{j}_wave"] == "center") == [2, 5][j]
    assert len(blocks) == [1, 4][j]
    z, ax, b = stokes(blocks)
    print("VLT axes and quadrupoles, by block", ax, b)
    m = grid()[2]
    print("U/Q scatter", np.std(z.imag[m]) / np.std(z.real[m]))
    check(ax[:, 0], [[122.19, 119.28, 134.51], [107.68, 108.25, 89.46]][j], 0.02)
    print(
        "Annulus choices",
        np.array(
            [stokes(blocks, *r)[1][0, 0] for r in [(160, 450), (200, 420), (250, 550)]]
        ),
    )
    r = e[f"sky{j}"]
    a, b = r[e[f"neighbors{j}"] == TARGET[j]][0, :2]
    sep = 3600 * np.hypot((r[:, 0] - a) * np.cos(np.radians(b)), r[:, 1] - b)
    k = np.argsort(sep)[1]
    print("Nearest other DR4 entry, arcseconds and G", sep[k], r[k, 2])
    check(sep[k], [3.4864, 7.9075][j], 0.001)
    t = x.set_index("tid").loc[e[f"match{j}"]]
    g = e[f"asas{j}"]
    assert np.all(abs(t.mjd.values - g[:, 0]) < 0.25)
    for band in ("V", "g"):
        pick = e[f"band{j}"] == band
        print(
            "ASAS-SN",
            band,
            pick.sum(),
            (
                spearmanr(t.mag.values[pick], g[pick, 1]).statistic
                if pick.sum() >= 3
                else "too few"
            ),
        )


def scaling(x, h, j):
    fit = exponent(x)
    print("Beta, SE, min/max deletion, RMS at 0/fitted/1", fit)
    check(fit[:2], [[0.44055, 0.07125], [0.56896, 0.09554]][j])
    print("Color correlation", x.mag.corr(x.color))
    for key, kwargs in [
        ("equal group", dict(uniform=True)),
        ("fourth harmonic", dict(harm=2)),
        ("offset +.003", dict(zero=0.003)),
        ("offset -.003", dict(zero=-0.003)),
        ("color", dict(add=x.color.values - x.color.median())),
    ]:
        print(key, exponent(x, **kwargs)[:2])
    for sel in [
        split(x),
        ~split(x),
        x.fov == 0,
        x.fov == 1,
        x.cls == 0,
        x.cls == 1,
        x.mag < x.mag.quantile(0.9),
    ]:
        print("Time / field / window / omit extreme", sel.sum(), exponent(x[sel])[:2])
    for t in local(x, h):
        print("Field subtraction", len(t), exponent(t)[:2])
    r = contrasts(x)
    print("Later and leave-run-out RMS, wins, mean gain / SE", r)
    print("Static and steady halo, then plus color or quadratic G", impostors(x))
    print("Time-matched empirical law challenges", screen_challenge(x, h))
    for sep in [3, 5, 10]:
        t = repeated(x, sep)
        counts = (len(t), sum(t[:, 5] > t[:, 4]), sum(t[:, 6] < t[:, 4]))
        print("Paired angles", sep, counts)
        if sep == 5:
            assert counts == [(13, 10, 13), (11, 8, 9)][j]
    return fit


def no_flags(s, p, e, ids):
    # First flag word must be zero, second word still carries diagnostic
    # counts, including reliability masks from the point-source fit.
    flag = e["af_flags"][:, 0]
    clean = p[flag == 0]
    n = s.tid.map(clean.tid.value_counts()).fillna(0)
    d = calibrate(s.assign(n=n), clean, ids)[0]
    for j, k in enumerate(TARGET):
        used = p.tid.isin(s.loc[(s.sid == k) & (s.n >= 3), "tid"])
        sm_used = np.isin(e["sm_id"], s.loc[s.sid == k, "tid"])
        count = int(np.count_nonzero(flag[used] & 256))
        sm_count = int(np.count_nonzero(e["mapper_flags"][sm_used, 0] & 256))
        reasons = e["selection"][e["selection"][:, 1] == k, 2]
        print("Selection", k, np.unique(reasons, return_counts=True))
        print("AF and SM with saturation flags", count, sm_count, sm_used.sum())
        assert count == [34, 69][j] and sm_count == [68, 66][j]
        x = d[d.sid == k]
        print(
            "Clear first flag",
            len(x),
            mean_angle(x),
            exponent(x),
            test(x, PA[j], 32768)[-1],
        )
        check(
            [len(x), mean_angle(x)[0], exponent(x)[0]],
            [[71, 117.52, 0.464], [59, 103.19, 0.587]][j],
            0.006,
        )


def audit():
    s, p, a, d, z, e, fields = evidence(True)
    ids = sum(fields, [])
    no_flags(s, p, e, ids)
    calibration(d, z, fields)
    sm = (
        pd.DataFrame(e["sm_pix"], columns=P)
        .assign(tid=e["sm_id"])
        .merge(s, on="tid", validate="one_to_one")
    )
    sm = adjust(sm, ids, loo=True)
    print("SM DF Tau", broadening(sm[sm.sid == BENCH[0]]))
    harm = {2: d}
    for m in (1, 3, 4, 5, 6):
        harm[m] = calibrate(s, p, ids, False, m)[0]
    for j, (k, pa) in enumerate(zip(TARGET, PA)):
        x = d[d.sid == k]
        print(
            NAMES[j],
            a[a.sid == k],
            len(x),
            int(x.n.sum()),
            "CCDs",
            x.mjd.min(),
            x.mjd.max(),
        )
        assert (len(x), int(runs(x)[-1] + 1)) == [(75, 50), (66, 30)][j]
        assert (x.multi == 0).all() and (x.blend == 0).all()
        assert not gate(test(x, pa, 32768), pa)
        f = report(x, pa)
        check(
            [f["b"], f["se"]], [[0.001166, 0.000583], [0.000941, 0.003992]][j], 0.000001
        )
        assert f["hits"] == [3, 12308][j]
        forecast = loss(x, pa)
        print("Reserve predictions", forecast)
        check(
            forecast[0][:3], [[9.006, 8.181, 6.724], [8.536, 12.576, 6.354]][j], 0.001
        )
        if j == 1:
            motion = motion_forecast(x, 226.86)
            print("Position forecast", motion)
            check(motion[0], -0.15287)
        h = d[d.sid.isin(fields[j])]
        angle = orientation(x, h, pa)
        check(angle[:2], [[117.59, 10.65], [103.85, 2.20]][j], 0.01)
        blocks = e[f"blocks{j}"]
        outside(j, e, x, blocks)
        stats = stable(blocks, x)
        print("VLT static normalization and later RMS (observed vs turned)", stats)
        check(stats[:, 1], [[8.720, 10.066], [9.021, 11.246]][j], 0.002)
        scaling(x, h, j)
        a0, a1 = blend(x), blend(x, True)
        print("Fixed and changing single point", a0, a1)
        for m in sorted(harm):
            u = harm[m]
            v = u[u.sid == k]
            print(
                "AF harmonic, PA, beta and error", m, broadening(v)[0], exponent(v)[:2]
            )
            if m <= 3:
                sims = [c[1] for c in view(blocks, v, m)]
                resid = [
                    np.sqrt(np.mean((variables(v)[2] - point_prediction(v, t, m)) ** 2))
                    * 1000
                    for t in [a0, a1]
                ]
                print("RMS VLT, turned, free and point rivals", sims, resid)
                if m == 2:
                    check(
                        sims, [[6.637, 11.261, 6.385], [7.149, 9.733, 5.926]][j], 0.002
                    )
        for low in (10.5, 9):
            stat = predict(x, sm[sm.sid == k], low)
            print("Mapper", low, stat)
            if low == 10.5:
                check(stat[-1][[0, 2], 2], [[2.740, 1.084], [1.336, 2.479]][j], 0.002)
    print(
        "PASS · Both disk directions reproduced. Neither star passed the planned interaction or Sky Mapper test."
    )


if __name__ == "__main__":
    audit()
