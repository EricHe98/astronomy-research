"""Offline regression and evidence export. No network, local cache or pickle."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from aras import paired
from lines import blind, rvfit
from measure import (
    TC,
    P,
    astro,
    banddata,
    coeff,
    cycle,
    line_check,
    masses,
    matched,
    report,
    stress,
    target,
    trials,
    transfer,
)
from motion import (
    BH3,
    T0,
    experiments,
    field,
    fit,
    free,
    orient,
    scan,
    select,
    sky,
    solve,
)
from numpy.testing import assert_allclose
from uves import compare, depth, nightly

DIGEST = "4c123e6321bfe14a507d76640d82c757363bb9f211dd31130691ccdf6eb0a679"


def rows(a, path):
    ledger, uv, ga, red, core, t, o = target(a)
    bands, _, mask = banddata(a, ledger)
    mg = matched(red, core)
    with open(path, "w", encoding="utf8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "series",
                "observer",
                "JD_minus_2400000",
                "phase",
                "red_or_literature",
                "Mg5184",
                "Ca6439",
                "difference",
                "K5190_window",
                "K5200_window",
                "mask5190",
                "mask5200",
                "Halpha_wings",
            ]
        )

        def line(name, obs, date, *v):
            w.writerow(
                [
                    name,
                    obs,
                    f"{date:.5f}",
                    f"{cycle(date):.6f}",
                    *[f"{x:.3f}" if np.isfinite(x) else "" for x in v],
                    *([""] * (9 - len(v))),
                ]
            )

        for k in ["DK94", "FJHS00", "CASLEO", "cF"]:
            for date, v in a[k]:
                line(k, "", date, v)
        for (date, v), (_, ha) in zip(uv, compare(ledger, a["alpha"])):
            line("UVES_full", "", date, v, *[np.nan] * 7, ha)
        for i, (date, v) in enumerate(red):
            line(
                "UVES_paired",
                "",
                date,
                *mg[i, :4],
                bands[0, 0, i, 1],
                bands[3, 0, i, 1],
                mask[0, 0, i, 1],
                mask[1, 0, i, 1],
            )
        for date, v in ga[:, :2]:
            line("Gaia_RVS", "", date, v)
        for j, d in enumerate(t):
            line("ARAS", o[j], d, *a["ARAS"][j, :4])


def check(a, details=False):
    ledger, uv, ga, red, core, t, o = target(a)
    assert [len(q) for q in (ledger, uv, ga, red, t, np.unique(t // 1))] == [73, 36, 15, 35, 42, 39]
    assert len(set(r[0] for r in ledger)) == 73
    assert [len(a[k]) for k in ["DK94", "FJHS00", "CASLEO", "wings"]] == [45, 15, 28, 28]
    assert_allclose(
        [coeff(uv)[0], coeff(ga[:, :2])[0], coeff(red)[0]], [20.1575, 22.2233, 20.0625], atol=0.001
    )
    assert_allclose(
        [
            coeff(nightly(ledger, a["uv"], **kw))[0]
            for kw in [{"corr": True}, {"seed": True}, {"setup": 1}, {"seg": slice(7, 13)}]
        ],
        [20.1395, 20.4192, 19.8993, 19.5829],
        atol=0.001,
    )
    assert_allclose(np.std(a["uv"][:, -1, 0]), 0.31259, atol=0.0001)
    for j in range(2):
        shape = depth(ledger, a["peaks"][:, j])
        assert np.isfinite(shape).all()
        assert abs(coeff(np.c_[uv[:, 0], shape[:, 0]])[0] - [20.445, 20.121][j]) < 0.01
    for q in [uv, ga[:, :2]]:
        assert abs(blind(*q.T, np.ones(len(q)))[0] / P - 1) < 0.1
    assert_allclose(
        [coeff(ga[:, [0, j]])[0] for j in [5, 6, 7, 8]], [22.16, 22.4, 22.2, 75.5], atol=2.0
    )
    bands, fakes, masked = banddata(a, ledger)
    assert_allclose(
        [coeff(q)[0] for q in [bands[0, 0], bands[3, 0], *masked[:2, 0]]],
        [13.492, 17.35, 18.111, 18.948],
        atol=0.002,
    )
    assert max(abs(coeff(z)[0] - 17.5) for band in fakes for z in band) < 0.04
    assert_allclose(
        report(np.c_[red[:, 0], matched(red, core)[:, 3]])[[5, 8]], [18.904, 1.276], atol=0.002
    )
    scores = transfer(a)
    assert a["shape_aras"].shape == (2, 42, 7, 6)
    assert_allclose(np.linalg.norm(a["shape_aras"], axis=-1), 1, atol=1e-7)
    assert (scores[:, :3, 0] < scores[:, :3, 1]).all()
    assert (scores[:, 3:, 0] > scores[:, 3:, 1]).all()
    assert_allclose(scores[1, [2, 4]], [[0.1862, 0.4497], [0.6005, 0.2655]], atol=0.0001)
    for k in ["ARAS", "header", "injectA", "injectB"]:
        v = a[k]
        b, e, omit, c = paired(t, o, v)
        print(
            k,
            "sine, night SE, omitted observers, tail/8192",
            round(b[3], 3),
            round(e[3], 3),
            omit[:, 3].round(3),
            c[3],
        )
        if k.startswith("inject"):
            assert abs(b[3]) < 1 and abs(b[0] - 20) < 0.1
        else:
            assert np.all(np.abs(v[:, 3] - (v[:, 0] - v[:, 1])) < 1.0e-5)
            assert b[3] > 3 * e[3] and (omit[:, 3] > 0).all() and c[3] == 0
            u = stress(t, o, v[:, 3])
            assert min(u[[1, 4, 7]]) > 12
            print("night / 30-day / year and season sign tail", u.round(3))
    assert_allclose(
        stress(t, o, a["ARAS"][:, 3])[[0, 3, 6, 9]], [15.088, 2.203, 2.859, 2.909], atol=0.002
    )
    local = a["local"][:, :, 0].mean(axis=1) - a["ARAS"][:, 1]
    print("nearby control", stress(t, o, local).round(3))
    assert abs(stress(t, o, local)[0] - 15.576) < 0.01
    print(
        "7 A wings and other half spacings",
        np.round([coeff(compare(ledger, a["alpha"], j))[0] for j in range(4, 11)], 3),
    )
    assert_allclose(coeff(compare(ledger, a["alpha"]))[:2], [5.701, -0.460], atol=0.001)
    assert_allclose(masses(20.16), [0.385, 1.266], atol=0.002)
    nulls, pred, se = line_check(a)
    assert_allclose(nulls, [4.285, 21.744, 13.586], atol=0.001)
    assert_allclose(pred[:2], [1.310, 0.011], atol=0.001)
    assert 3.0 < se < 3.1
    print(
        "stationary / terrestrial / giant RMS", nulls.round(3), "combined ARAS error", round(se, 3)
    )
    # Controls and original directional test.
    for k, period in [("BH1", 185.6), ("T", 227.5494), ("RS", P)]:
        x = select(a["scan" + k])
        z = scan(x)
        assert abs(z[0] / period - 1) < 0.10
        print(k, len(x), np.round(z, 3))
        if k == "T":
            assert_allclose(free(x, *T0[k])[3:5], [64.30, 352.3], atol=0.1)
    x = select(a["scanBH3"])
    assert_allclose([orient(x, BH3)[3], fit(x, sky(x, BH3))[1][-1]], [110.56, 0.991], atol=0.05)
    tt, vt, rv = a["T"].T
    assert abs(blind(tt, vt, np.ones_like(vt))[0] - 227.55) < 1
    assert abs(rvfit(tt, vt, np.ones_like(vt), *T0["T"])[0] - 23.67) < 0.05
    assert sum(np.isfinite(rv)) == 87 and len(a["V"]) == 26 and a["V"][:, 3].max() < 3
    v = select(a["scanV"])
    for d in [v, v[(v[:, 0] < 58722) | (v[:, 0] > 58822)]]:
        print("V3890", len(d), np.round(scan(d), 3), free(d, *T0["V"]).round(3))
    x, phase, r = astro(a)
    assert_allclose(r[0], [48.601, 0.48235, 0.1961, 68.807, 184.181], atol=0.002)
    ctrl = field([a["field" + str(j)] for j in range(24)])
    assert (abs(ctrl[:, 9] / P - 1) < 0.1).sum() == 20 and (abs(ctrl[:, 16] - 180) < 20).sum() == 20
    assert np.max(ctrl[:, 5]) < 0.21 and 1 - free(x, P, TC)[0] / fit(x)[0] > 0.79
    assert a["region"].shape == (2, 1201) and np.isfinite(a["region"]).all()
    assert len(a["cF"]) == 20 and abs(coeff(a["cF"])[0] - 7.556) < 0.001
    print("Brandi cF, nights and sine fit", len(a["cF"]), coeff(a["cF"]))
    if details:
        trials(a)
        for k, value in experiments(a["scanRS"], phase).items():
            print(k, value.round(4))
        for j, z in enumerate(ctrl):
            print("control", j, z.round(3))
        print("core extrema", np.sum((core <= -84) | (core >= 4), axis=0))
        print("proxy fits", [(k, round(solve(x, phase, i0=k)[0][0], 2)) for k in (39, 45, 54, 75)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--details", action="store_true")
    p.add_argument("--figure")
    p.add_argument("--table")
    p.add_argument("--compare", help="Independent archive rebuild, compared by numerical content")
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    f = Path(__file__).with_name("evidence.npz")
    assert hashlib.sha256(f.read_bytes()).hexdigest() == DIGEST
    a = dict(np.load(f, allow_pickle=False))
    check(a, args.details)
    if args.compare:
        b = dict(np.load(args.compare, allow_pickle=False))
        assert a.keys() == b.keys()
        for k in a.keys() - {"metadata"}:
            assert_allclose(a[k], b[k], rtol=1e-6, atol=1e-4, equal_nan=True, err_msg=k)
        x, y = [json.loads(d["metadata"].item()) for d in (a, b)]
        for k in ("ids", "controls", "uv", "aras"):
            assert x[k] == y[k], k
        print(
            "Changed download hashes",
            sorted(k for k in x["sha256"] if x["sha256"][k] != y["sha256"].get(k)),
        )
    if args.figure:
        from figure import draw

        draw(a, args.figure)
    if args.table:
        rows(a, args.table)
    print("PASS · RS Oph · 73 UVES products / 35 matched nights · 42 ARAS spectra / 39 nights")
