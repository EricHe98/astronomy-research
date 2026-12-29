"""Offline checks of the two timing tests, ground profiles and model scores."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from calibrate import TABLE, concise
from forecast import RADII, VALID, ph_errors
from ground import GROUPS, compare
from score import PUB_ERR, PUBLISHED, ensemble, evaluate, likelihood, load, power
from transits import ALL_CENTERS, ALL_SECTORS, fit

FROZEN = "709f37beb79f2c11376122fbaec59042c8c84775b9e1be805975697502b34cae"


def measurements(ref, test):
    stamps = np.load("windows.npz")
    old = ref["calibration"]
    n = 0
    for i, s in enumerate(ALL_SECTORS):
        values = (old if i < 10 else test)[str(s)]["fits"]
        raw = stamps[f"{s}_sap"]
        assert np.all(abs(raw[0] - ALL_CENTERS[i]) < 0.81)
        assert np.all(np.diff(raw[0]) > 0)
        for k, expected in values.items():
            options = {
                "linear": {"degree": 1},
                "symmetric": {"asym": False},
                "short": {"span": 0.65},
                "sky": {"sky": True},
            }.get(k, {})
            a = stamps[f"{s}_pdc"] if k == "pdc" else raw
            if k == "strict":
                a = a[:, a[4] == 0]
            result = concise(fit(a, i, **options), i)
            if expected is None:
                assert result is None
                continue
            assert result["hit"] == expected["hit"], (s, k, result)
            assert result["n"] == expected["n"]
            for var, tol in [("mid", 0.00008), ("h", 0.006), ("depth", 0.006), ("score", 0.01)]:
                assert abs(result[var] - expected[var]) < tol, (
                    s,
                    k,
                    var,
                    result[var],
                    expected[var],
                )
        assert values["sap"]["hit"] == (s != 30)
        if i in VALID:
            assert abs(values["sap"]["mid"] - TABLE[i, 0]) * 1440 < 12
            n += 1
        if i >= 10:
            frame = test["audit"]["pixel"][str(s)]
            assert np.linalg.norm(frame["shift"]) < 0.23
            assert abs(frame["profile"]["mid"] - values["sap"]["mid"]) * 1440 < 8
    assert n == 9
    trials = [t for r in old.values() for t in r["trials"]]
    assert len(trials) == 135 and sum(t["recovery"]["hit"] for t in trials) == 114
    assert not any(t["null"]["hit"] for t in trials)
    peers = [k for r in old.values() for k in r["field"].values()]
    assert len(peers) == 90 and not any(k and k["hit"] for k in peers)
    later = [c["result"] for s in ALL_SECTORS[10:] for c in test[str(s)]["field"].values()]
    assert len(later) == 40 and sum(bool(r and r["hit"]) for r in later) == 1
    assert test["96"]["field"]["s96_260076490"]["result"]["hit"]
    residuals = [x[3] for x in test["audit"]["stellar"] if x[1] == "A"]
    assert len(residuals) == 7 and 1 < max(abs(np.array(residuals))) < 1.04


def edge_offsets(tfe, mid, duration, width=24, span=168):
    """Separate local half-depth times in minutes relative to published contacts."""
    from transits import uneclipsed

    t, y, e = tfe[:3]
    edges = []
    offsets = np.arange(-108, 109, 2)
    for sign in (-1, 1):
        x = (t - mid - sign * duration / 48) * 1440
        use = (abs(x) < span) & uneclipsed(t)
        if use.sum() < 8:
            edges.append(np.nan)
            continue
        z = x[use]
        w = 1 / e[use]
        b = (y[use] - np.median(y[use])) * w
        ramp = np.clip(0.5 + sign * (z[:, None] - offsets) / width, 0, 1)
        slopes = np.broadcast_to(z[:, None], ramp.shape)
        a = np.stack([np.ones_like(ramp), slopes, ramp], axis=-1) * w[:, None, None]
        coef = np.linalg.pinv(a.transpose(1, 0, 2)) @ b
        cost = np.sum((b[:, None] - np.einsum("ijk,jk->ij", a, coef))**2, axis=0)
        j = np.argmin(np.where(coef[:, 2] > 0, cost, np.inf))
        # A grid-edge solution is not an observed contact.
        good = 0 < j < len(offsets) - 1 and coef[j, 2] > 0
        edges.append(offsets[j] if good else np.nan)
    return np.array(edges)


def contact_test():
    """Retrospective edge check using no stellar shape, acceleration or common depth."""
    stamps = np.load("windows.npz")
    times = np.r_[TABLE[:, 0], PUBLISHED, 4025.5927]
    durations = np.r_[TABLE[:, 2], 7.84, 7.39, 10, 6.31]
    earlier = []
    for i in VALID:
        stamp = stamps[f"{ALL_SECTORS[i]}_sap"]
        earlier.append(edge_offsets(stamp, times[i], durations[i], 30 if i == 0 else 24).mean())
    np.testing.assert_equal(earlier, [-5, 3, -2, 0, -9, 2, -10, 8, -12])
    print("Earlier half-depth averages minus Table 1 (min)", earlier)
    for i, (expected, bounds) in enumerate(
        [((40, 22), (28, 32)), ((76, 38), (56, 60)),
         ((np.nan, 0), (51, 76)), ((66, 46), (51, 58))], 10
    ):
        s = ALL_SECTORS[i]
        trial = []
        for key in ("sap", "pdc"):
            stamp = stamps[f"{s}_{key}"]
            offset = edge_offsets(stamp, times[i], durations[i])
            np.testing.assert_equal(offset, (np.nan, 48) if s == 96 and key == "pdc" else expected)
            trial.extend(
                edge_offsets(stamp, times[i], durations[i], h, d).mean()
                for h in (16, 24, 32) for d in (144, 168, 180)
            )
        limits = (np.nanmin(trial), np.nanmax(trial))
        failures = np.isnan(trial).sum()
        assert limits == bounds and failures == (8 if s == 96 else 0)
        print(s, "SAP edges, range of averages, lost / 18", expected, limits, failures)


def decisions(ref, test):
    fits = [test[str(s)]["fits"] for s in ALL_SECTORS[-4:]]
    y = (np.array([f["sap"]["mid"] for f in fits]) - np.r_[PUBLISHED, 4025.5927]) * 1440
    err = np.array([ph_errors(f, i)[0] for i, f in enumerate(fits, 10)])
    np.testing.assert_allclose(y, [34.48, 57.95, 46.24, 55.59], atol=0.01)
    np.testing.assert_allclose(err, [8.4, 8.4, 32.49, 8.4], atol=0.01)
    z = y / np.sqrt(err**2 + 16 + np.r_[PUB_ERR, 1440 * 0.0159] ** 2)
    np.testing.assert_allclose(z, [1.956, 2.738, 1.100, 2.249], atol=0.001)
    p = 2 * ndtr(-z)
    assert np.array_equal(p[:3] * 3 < 0.05, [False, True, False]) and 0.024 < p[1] * 4 < 0.025
    # Equal-distance contacts for the same accelerating chord used by
    # transits.shape: dt + a*dt²/2 = ±h/48, with dt in days, h in hours.
    from transits import ACC

    offsets = []
    for a, f in zip(ACC[-4:], fits):
        edges = (np.sqrt(1 + 2*a*np.array([-1, 1])*f["sap"]["h"]/48) - 1)/a
        offsets.append(edges.mean()*1440)
    np.testing.assert_allclose(offsets, [-2.68, 2.83, -3.34, .97], atol=.01)
    assert not fits[2]["sky"]["hit"] and fits[2]["sky"]["depth"] > 4.5
    print("Contact mean minus minimum separation (min)", np.round(offsets, 2))
    assert len(ref["rv"]) == 184 and sum(not r[-1] for r in ref["rv"]) == 161
    assert sum(r[4] for b in ref["refits"] for r in b) == 156
    revised = {**ref, "refits": test["audit"]["retried"]}
    assert sum(r[4] for b in revised["refits"] for r in b) == 192
    C = np.diag(err[:3] ** 2) + 16
    for r in (ref, revised):
        for v in range(3):
            forecasts = ensemble(r, v)
            modes = []
            for ix in [[0, 1, 2], [1, 2], [0, 2], [0, 1]]:
                scores = np.array([likelihood(y[:3], mu, c + C, ix) for mu, c in forecasts])
                modes.append(np.argmin(scores))
            assert modes == ([1, 0, 1, 1] if v < 2 else [0, 0, 0, 0])
    m = test["audit"]["updated"]
    assert len(m) == 9 and all(z["ok"] for z in m)
    assert min(z["cost"][0] for z in m[6:]) > 56
    assert max(z["cost"][0] for z in m[:6]) < 15
    print("Physical fits by event, min–max center and union of ±2 local errors (BTJD)")
    for i in range(4):
        t = np.array([z["centers"][i] for z in m[:6]])
        w = np.array([z["err"][i] for z in m[:6]]) / 720
        print(np.round([t.min(), t.max(), (t - w).min(), (t + w).max()], 5))
    print("Post-retry ensemble (192/192 converged)")
    for v, target in enumerate(([7.44, 7.54, 15.37], [4.63, 4.12, 4.37])):
        costs = [(y[:3] - mu) @ np.linalg.solve(c + C, y[:3] - mu)
                 for mu, c in ensemble(revised, v)]
        np.testing.assert_allclose(costs, target, atol=.01)
    june = [mu[1] for mu, _ in ensemble(revised, 0)]
    np.testing.assert_allclose(np.ptp(june), 92.4, atol=.1)
    power(revised)
    evaluate(revised, test)


def ground_test(test):
    assert [len(v) for v in test["ground"]["visits"]] == [133, 180, 124, 162, 204]
    for mode in ["constant", "linear", "quadratic", "supplied"]:
        march = compare(test, [2], 1, mode)
        dec = compare(test, GROUPS[2], 2, mode)
        assert march[0] > 6 and dec[0] > 9 and 58 <= dec[4] <= 66
        for id in (3, 4):
            assert compare(test, [id], 2, mode)[0] > 0
        print("LCO", mode, "March and December gains", np.round([march[0], dec[0]], 2))
        if mode == "supplied":
            np.testing.assert_allclose(dec[[0, 2, 3]], [50.34, 2.151, 3.263], atol=.01)
        if mode == "linear":
            assert dec[2] == 0
            np.testing.assert_allclose(dec[3], 1.415, atol=.002)
            np.testing.assert_allclose([march[0], dec[0], dec[1]], [6.66, 9.43, 8.17], atol=0.02)
    assert 2.45 < compare(test, [3, 4], 2, red=1.0)[0] < 2.55
    assert compare(test, [0, 1], 0, "linear")[4] == 42


def orbits(ref, test):
    from forecast import FUTURE, fast, problem
    from score import december
    from sky import refine

    for row in ref["fits"] + ref["no_outer"]:
        j = ["joint", "ESPRESSO", "HARPS"].index(row["family"])
        pred, blocks, *_ = problem(j, row["train"], row["wide"], row["jitter"], row["outer"])
        x = np.array(row["x"])
        np.testing.assert_allclose(pred(x, 0.11)[0], row["t"], atol=1e-6, rtol=0)
        np.testing.assert_allclose([z @ z for z in blocks(x)], row["chi"], atol=0.02)
    from forecast import FAMILIES, SCALE

    # The original count included two conjunctions far from the disk.
    coverage = test["coverage"].values()
    t = np.arange(min(v[0] for v in coverage), max(v[1] for v in coverage), .05)
    state = fast(FAMILIES[1], .11)(t)
    rel = state[:, 2] - state[:, 0]
    q = (rel[:, :2] * rel[:, 3:5]).sum(1)
    k = np.flatnonzero((q[1:] >= 0) & (q[:-1] < 0) & (rel[1:, 2] > 0))
    near = np.linalg.norm(rel[k, :2], axis=1) < .012
    assert len(k) == 6 and near.sum() == 4
    np.testing.assert_allclose(t[k[near]], ALL_CENTERS[-4:], atol=.12, rtol=0)
    print("Conjunctions and separations (BTJD, au)", np.c_[t[k], np.linalg.norm(rel[k, :2], axis=1)])
    for row in test["audit"]["updated"]:
        j = row["j"]
        a = np.array(row["params"])
        # Stored post-season solutions contain physical elements, whereas
        # problem() accepts normalized displacements from the family center.
        outer = row["outer"]
        _, blocks, _, _, params, _ = problem(j, 13, row["wide"], 4.0, outer)
        live = 21 if outer else 14
        x = (a[:live] - FAMILIES[j][:live]) / SCALE[j][:live]
        np.testing.assert_allclose(params(x), a, atol=1e-12, rtol=0)
        costs = [v @ v for v in blocks(x)]
        np.testing.assert_allclose(costs, row["cost"], atol=.02, rtol=0)
        print("Updated j/outer, transit, width, eclipse, RV, regularizer",
              j, outer, np.round(costs, 2))
        centers = refine(fast(a, 0.11), a, FUTURE, RADII[j])[:, 0]
        np.testing.assert_allclose(centers, row["centers"], atol=1e-6, rtol=0)
    q = december(ref, test)
    np.testing.assert_allclose(
        [r[4] for r in q], [34.68, 60.22, 35.01, 22.43, 61.43, 25.04], atol=0.1
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--orbits", action="store_true")
    opt = p.parse_args()
    assert hashlib.sha256(Path("prediction.json.gz").read_bytes()).hexdigest() == FROZEN
    ref = load()
    test = load("test.json.gz")
    measurements(ref, test)
    contact_test()
    decisions(ref, test)
    ground_test(test)
    if opt.orbits:
        orbits(ref, test)
    print("PASS — 14 TESS windows, 5 LCO series, archive controls and forecast checks")
