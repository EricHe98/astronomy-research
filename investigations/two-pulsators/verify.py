"""Cache-free check of held-out forecasts, projected delays, spectroscopy and masses."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from calibrate import benchmarks, coverage, simulate
from forecast import make, score
from motion import ellipse, fit, masses, model, solve, split
from obtain import GIANT
from pulses import FOLLOW, modes, report
from spectra import compare
from uncertainty import checks, draw, masses_at


def inputs():
    d = pd.read_csv("orbits.csv", dtype={"source_id": str, "dr3_source_id": str})
    z = dict(np.load("sky.npz"))
    fore = pd.read_csv("forecast.csv")
    assert len(d) == 28 == d.KIC.nunique()
    assert set(z) == set(map(str, d.KIC))
    for r in d.itertuples():
        x = z[str(r.KIC)]
        assert x.shape[1] == 9 and np.all(np.diff(x[:, 0]) >= 0)
        repeat = np.flatnonzero(np.diff(x[:, 0]) == 0)
        if len(repeat):
            assert (
                r.KIC == 9242383
                and len(repeat) == 1
                and x[repeat[0] : repeat[0] + 2, 6].all()
            )
        assert np.isfinite(x).all() and (x[:, 5] >= 3).all()
    return d, z, fore


def costs(r, x, fore):
    tr = split(x)
    early = fore[fore.KIC == r.KIC].set_index("model").cost
    later = score(r, x, fore)
    sky = fit(x, r)
    tie = fit(x, r, "locked")
    single = fit(x, r, "base")
    out = {
        "n_train": tr.sum(),
        "n_test": (~tr).sum(),
        "gain_train": early["base"] - early["free"],
        "gain_test": later["base"] - later["free"],
        "locked_test": later["base"] - later["locked"],
        "gain_full": single.chi - sky.chi,
        "chi": sky.chi,
        "dof": len(x) - 9,
        "lock_cost": tie.chi - sky.chi,
        "over_acc": fit(x, r, "acc").chi - sky.chi,
        "over_annual": fit(x, r, "annual").chi - sky.chi,
    }
    for floor in (0.08, 0.30):
        out[f"gain_{round(floor * 100):02d}"] = (
            fit(x, r, "base", floor).chi - fit(x, r, floor=floor).chi
        )
    out["gate"] = (
        len(x) >= 24
        and out["n_test"] >= 6
        and out["gain_train"] > 25
        and out["gain_test"] > 0
        and out["gain_full"] > 40
    )
    if out["gate"]:
        outcome = "sky pass"
        if sky.chi > 2 * out["dof"]:
            outcome = "residuals too large"
        elif out["lock_cost"] > 9:
            outcome = "argument mismatch"
        elif min(out["over_acc"], out["over_annual"]) <= 0:
            outcome = "sky rival"
    elif out["gain_train"] <= 25:
        outcome = "weak training"
    elif out["gain_test"] <= 0:
        outcome = "failed prediction"
    else:
        outcome = "weak combined"
    out["decision"] = outcome
    return out


def ledger(d, z, fore):
    rows = []
    for r in d[~d.KIC.isin(GIANT)].itertuples():
        x = z[str(r.KIC)]
        item = {"KIC": r.KIC, "primary": r.P <= 1500, "period_d": r.P, "n": len(x)}
        if not len(x):
            item.update(gate=False, decision="no match")
        else:
            item.update(costs(r, x, fore))
            if r.P <= 1500:
                win = simulate(x, r, 0, 0, n=4096)[0]
                item["null_4096"] = int(win.sum())
            if r.KIC == 2571868:
                item["decision"] = "sky pass, second clock uncertain"
            if r.KIC in FOLLOW and r.KIC != 6509175:
                a = fit(x, r)
                item.update(inclination=a.inc, mas=a.axis, parallax=a.plx)
                if r.KIC in FOLLOW[:2]:
                    item.update(zip(["M1", "M2"], masses(r, a.ci)))
        rows.append(item)
    return (
        pd.DataFrame(rows)
        .sort_values(["primary", "KIC"], ascending=[False, True])
        .reset_index(drop=True)
    )


def detailed(r, x, z, g, rv, audit):
    k = r.KIC
    f = fit(x, r)
    report(r, z)
    print(
        "RV, shift, vertical curvature at two smoothings (coefficient, flips >= score)",
        compare(r, rv).round(4).tolist(),
    )
    if audit:

        def penalty(angle):
            return min(
                solve(
                    model(x, r, "locked", ci=j * np.cos(np.radians(angle))),
                    x[:, 3],
                    np.hypot(x[:, 4], 0.15),
                )[2]
                - f.chi
                for j in [-1, 1]
            )

        print(
            "Fixed-tilt cost increments at 0, 25, 40, 55, 75, 90 degrees",
            np.round([penalty(i) for i in (0, 25, 40, 55, 75, 90)], 3),
        )
        grid = np.geomspace(40, 4000, 1300)
        costs = np.array([fit(x, r._replace(e=0, P=p)).chi for p in grid])
        print(
            "best scanned circular period (d) and cost",
            np.round([grid[costs.argmin()], costs.min()], 2),
        )
        print(
            "shifted locked minus original free",
            np.round(
                [fit(x, r, "locked", shift=j / 8).chi - f.chi for j in range(1, 8)], 2
            ),
        )
    if k == 6509175:
        assert f.chi > 470 and fit(x, r, "locked").inc < 1.0
        return
    h = r.a1 / (r.a1 + r.a2)
    length = (r.a1 + r.a2) / 499.004784 / np.sqrt(1 - f.ci**2)
    frac = f.axis / (length * f.plx)
    print(
        "Free i and locked i, AU, secondary G fractions",
        np.round([f.inc, fit(x, r, "locked").inc, length, h - frac, h + frac], 3),
    )
    print(
        "Light fraction with +0.05 mas and +/-10% scale",
        np.round(
            [h - s * frac * f.plx / (f.plx + 0.05) for s in [0.9, 1.1, -0.9, -1.1]], 3
        ),
    )
    print(
        "M_G, ly, predicted component K (km/s)",
        np.round(
            [
                r.phot_g_mean_mag - 10 + 5 * np.log10(f.plx),
                3261.56 / f.plx,
                *[
                    a * 299792.458 * 2 * np.pi / (r.P * 86400 * np.sqrt(1 - r.e**2))
                    for a in [r.a1, r.a2]
                ],
            ],
            3,
        ),
    )
    if k not in FOLLOW[:2]:
        return
    print(
        "M1,M2 at free tilt, Gaia tilt and edge-on",
        np.round(
            [*masses(r, f.ci), *masses_at(r, g.inclination), *masses_at(r, 90)], 3
        ),
    )
    t, _fr, b, sc, y, _above = modes(r, z)
    assert all(np.sum((sc < 0.15) & (np.sign(b) == j)) >= 2 for j in (-1, 1))
    # Subtract the same affine delay space from the data and prediction.
    # One common light path cancels in the difference of the two groups.
    h = np.c_[np.ones(len(t)), t - t.mean()]

    def clean(a):
        return a - h @ np.linalg.lstsq(h, a, rcond=None)[0]

    u, v = (
        clean(np.median(y[:, (sc < 0.15) & (np.sign(b) == j)], axis=1)) for j in (-1, 1)
    )
    relative = clean(ellipse(t, r)[1]) * (r.a1 + r.a2)
    diagnostics = [np.corrcoef(u, v)[0, 1], np.std(v - u), np.std(v - u - relative)]
    print(
        "Two groups: correlation, common vs opposite delay RMS (s)",
        np.round(diagnostics, 3),
    )
    np.testing.assert_allclose(
        diagnostics,
        {4471379: [-0.97237, 760.866, 76.212], 9598448: [-0.99304, 1237.778, 67.836]}[
            k
        ],
        atol=0.001,
    )
    for e in [0.12, 0.15, 0.20, 0.25]:
        axes = sorted(
            abs(np.median(b[(sc < e) & (np.sign(b) == sg)])) for sg in [-1, 1]
        )
        print(
            "phase scatter cut, median axes and derived masses",
            e,
            np.round([*axes, *masses(r._replace(a1=axes[0], a2=axes[1]), f.ci)], 3),
        )
    sens = checks(x, r)
    print(
        "inclination range under deletions and nuisance fits",
        np.round([min(sens), max(sens)], 2),
    )
    for kind in ("blocks", "coupled", "floor"):
        draws = draw(r, x, style=kind)
        quant = np.percentile(draws[:, :3], [16, 84], axis=0)
        print(kind, "16th, 84th (i, M1, M2)", quant.round(3).tolist())
        if kind == "floor":
            print(
                "floor 2.5th and 97.5th",
                np.percentile(draws[:, 1:3], [2.5, 97.5], axis=0).round(2).tolist(),
            )
            expect = {
                4471379: [[1.45, 1.34], [2.64, 2.46]],
                9598448: [[1.54, 1.35], [1.89, 1.65]],
            }
            np.testing.assert_allclose(quant[:, 1:], expect[k], atol=0.012)


def cross_checks(d, z, cat, rv):
    """Retrospective sensitivities with the original survey gates untouched."""
    sample = d.loc[~d.KIC.isin(GIANT)].set_index("KIC")
    assert set(sample.index) == set(cat.index) and len(cat) == 24
    assert sample.source_id.sort_index().equals(cat.source_id.sort_index())
    assert cat.table.value_counts().to_dict() == {
        "two_body": 7, "acceleration": 2, "multiple": 1,
    }
    assert set(cat.index[cat.table == "acceleration"]) == {7838908, 8443311}
    np.testing.assert_allclose(
        cat.loc[[8233072, 10035772, 11445913, 8264543], "period"],
        [2054.335, 1645.923, 89.536, 314.062], atol=.001,
    )
    for r in d[d.KIC.isin([9598448, 4471379, 8264543, 8233072])].itertuples():
        k = r.KIC
        x = z[str(k)]
        f = fit(x, r)
        floor_rows = []
        for floor in (0., .034, .08, .15, .3):
            trial = fit(x, r, floor=floor)
            gain = fit(x, r, kind="base", floor=floor).chi - trial.chi
            floor_rows.append([floor, gain, trial.chi, trial.inc])
        print(k, "floor, gain, cost, folded tilt", np.round(floor_rows, 3).tolist())
        if k == 8264543:
            np.testing.assert_allclose(floor_rows[0][1], 627.97, atol=.01)
            print("Near miss, masses at published tilt", masses_at(r, cat.loc[k, "inclination"]))
            continue
        # A flux-weighted spectrum with equal absorption per unit G light
        # would follow the photocentre. The two possible nodes reverse the sign.
        rel_au = (r.a1 + r.a2) / (499.004784 * np.sqrt(1 - f.ci**2))
        delta = f.axis / (f.plx * rel_au)
        if k == 8233072:
            h = r.a1 / (r.a1 + r.a2)
            print("Secondary fractions, sky fit + timing axes", h - delta, h + delta)
            assert h - delta < 0 and h + delta > 1
            continue
        count = coverage(x, r, int(round(f.inc)), amp=f.axis)
        cycles = np.ptp(x[:, 0]) / r.P
        rms = np.sqrt(np.mean((x[:, 3] - f.pred)**2))
        slope = compare(r, rv)[0, 0]
        print(k, "cycles, RMS, central recoveries / 256, abs slope model and observed",
              cycles, rms, count, delta, slope)
        assert count == {9598448: 164, 4471379: 175}[k]
        np.testing.assert_allclose(
            [delta, slope, rms],
            {9598448: [.08336, -.357, .034], 4471379: [.17982, -.536, .0345]}[k],
            atol=.0006,
        )


def verify(write=False, audit=False):
    d, z, fore = inputs()
    early = {k: v[split(v)] if len(v) else v for k, v in z.items()}
    pd.testing.assert_frame_equal(
        fore, make(d, early), check_dtype=False, rtol=1e-5, atol=3e-6
    )
    df = ledger(d, z, fore)
    file = Path("decisions.csv")
    if write:
        df.to_csv(file, index=False, float_format="%.8g", lineterminator="\n")
    pd.testing.assert_frame_equal(
        df, pd.read_csv(file), check_dtype=False, rtol=1e-6, atol=1e-7
    )
    assert df.primary.sum() == 13 and len(df) == 24 and (df.n == 0).sum() == 1
    assert set(df[df.primary & df.gate].KIC) == set(FOLLOW) - {8264543}
    assert set(df[~df.primary & df.gate].KIC) == {8233072}
    assert set(df.dropna(subset=["M1"]).KIC) == set(FOLLOW[:2])
    print(
        df[["KIC", "primary", "gain_train", "gain_test", "gain_full", "decision"]]
        .round(2)
        .to_string(index=False)
    )
    v = df.set_index("KIC")
    np.testing.assert_allclose(
        v.loc[list(FOLLOW[:2]), ["M1", "M2", "inclination", "gain_test"]].values,
        [[1.91, 1.78, 55.96, 37.45], [1.67, 1.46, 74.93, 33.22]],
        atol=0.01,
    )
    assert v.null_4096.sum() == 328
    if audit:
        any_pass = np.zeros(4096, dtype=bool)
        for r in d[d.KIC.isin(df[df.primary].KIC)].itertuples():
            any_pass |= simulate(z[str(r.KIC)], r, 0, 0, n=4096)[0]
        print("Primary null families with any pass", any_pass.sum(), "of 4096")
        assert benchmarks(d, z) == 4
        for angle in (25, 55, 75, 85):
            print(
                "coverage",
                angle,
                sum(
                    coverage(z[str(r.KIC)], r, angle)
                    for r in d[d.KIC.isin(GIANT)].itertuples()
                ),
                "of 1024",
            )
    cat = pd.read_csv("published.csv", dtype={"source_id": str}).set_index("KIC")
    rv = pd.read_csv("velocities.csv", dtype={"transit_id": str})
    assert len(rv) == 183 == rv.transit_id.nunique() and cat.m2.isna().all()
    cross_checks(d, z, cat, rv)
    import tess

    with np.load("pulses.npz") as delays:
        for r in d[d.KIC.isin(FOLLOW)].itertuples():
            if r.KIC in tess.SETS:
                tess.check(r, delays)
            g = cat.loc[r.KIC]
            assert r.source_id == g.source_id
            detailed(r, z[str(r.KIC)], delays, g, rv, audit)
            if r.KIC == 2571868:
                _, _, b, sc, _, alias = modes(r, delays)
                assert (b[sc < 0.20] > 0).all() and alias[sc < 0.20].sum() == 1
            if r.KIC == 6509175:
                assert compare(r, rv)[0, 1] == 0
    print(
        "Verified 24 systems, 13 primary, four primary sky passes, two usable mass pairs."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true", help="only regenerate decisions.csv")
    p.add_argument(
        "--audit",
        action="store_true",
        help="also run benchmark injections and scan alternative orbits",
    )
    opt = p.parse_args()
    verify(opt.write, opt.audit)
