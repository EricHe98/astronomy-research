"""Replay the complete audit, generate the decision ledger and redraw the figure."""

import argparse
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from bundle import FILE, ROSTER, expand, load
from calibrate import diagnostic
from model import HOT, atmosphere, evaluate, planck, shape, single, tests
from spectra import audit, covariance, prepare
from states import changes, states


def identity(obj):
    assert obj["schema"] == 2
    assert set(obj["stars"]) == set(ROSTER.index)
    assert ROSTER.group.value_counts().to_dict() == {"control": 45, "case": 5, "check": 2}
    for n, s in obj["stars"].items():
        assert s["dr3"][0]["source_id"] == ROSTER.loc[n, "dr3"]
        assert isinstance(s["dr4"][0]["source_id"], str)
        x = expand(s["exposures"])
        assert x.id.is_unique and set(x.release) == {"dr1", "qr3"}
        assert ((x.start < x.mjd) & (x.mjd < x.end)).all()
        for k in ["mep", "signed"]:
            q = s[k]
            if q.get("matched", 0):
                assert sum(q["flags"].values()) == q["matched"]
        assert not x.query('status=="ok"')[["wl", "flux", "err", "power"]].isna().any().any()
        for r in x.query("status=='ok'").itertuples():
            pairs = r.neighbours.split("|") if r.nclose else []
            assert len(pairs) == r.nclose
            value = sum(abs(float(u) * float(f)) for _, u, f in (pair.split(":") for pair in pairs))
            assert np.isclose(value, r.leak_flux, rtol=2e-8, atol=1e-6)
    u = obj["stars"]["J2100+2122"]["signed"]
    assert u["flags"] == {"0,1": 50, "0,2": 228, "0,3": 9}
    # Regression cases include complete ties. A midrank is counted inclusively.
    a = pd.DataFrame(
        {"group": ["case"] * 3 + ["control"] * 10, "R": np.arange(13)[::-1], "change": [0] * 13}
    )
    assert tests(a)[0]["tail"] == 1 and tests(a)[1]["p"] == 1
    # Cross-check the batched power code against the independent rank DP.
    from itertools import combinations

    trial = np.array(list(combinations(range(13), 3)))
    base = np.arange(13, dtype=float) // 3
    changed = base + 1
    ps = tails(base, changed, trial)
    for i in (0, 41, 114, len(trial) - 1):
        case = np.isin(np.arange(13), trial[i])
        a["group"] = np.where(case, "case", "control")
        a["R"] = np.where(case, changed, base)
        assert tests(a)[0]["p"] == ps[i]


def benchmark(prepared):
    _x, floor, screen, field, _spectra, hist, syn, quiet = prepared
    assert ((syn.lo <= syn.mjd) & (syn.mjd <= syn.hi)).all()
    for label, t in [
        ("W1/W2", syn.pivot(index=["wd", "v"], columns="band", values="mjd")),
        (
            "D4/D6",
            pd.concat(_spectra).groupby([pd.Grouper(level=0), "v", "det"]).mjd.mean().unstack()[[4, 6]],
        ),
    ]:
        gap = (t.iloc[:, 0] - t.iloc[:, 1]).abs().dropna()
        print(label, "days", len(gap), gap.median(), gap.max())
    for n in ["2326+049", "2329+407", "0145+234"]:
        a = syn[syn.wd == n]
        assert set(a.band) == {1, 2} and screen.loc[n, "blend_ok"]
        assert (a.raw / a.err).groupby(a.band).median().min() > 5
    assert 6000 < syn[(syn.wd == "2326+049") & (syn.band == 1)].raw.median() < 9500
    assert len(quiet) >= 6
    for k in [1, 2]:
        a = syn[(syn.band == k) & syn.wd.isin(quiet)].groupby("wd").raw.median()
        ratio = np.array([f / hist[n][k - 1]["med"] for n, f in a.items()])
        # A whole-control split tests whether one half predicts the other.
        for ref, other in [(ratio[::2], ratio[1::2]), (ratio[1::2], ratio[::2])]:
            print("W", k, "control split", len(ref), np.median(ref), len(other), np.median(other))
    g = pd.DataFrame(
        {
            "wl": [2.1, 2.32, 2.55, 2.8, 3.0, 3.32, 4.12, 4.30, 4.54, 4.83],
            "stat": [2.0] * 10,
            "det": [3, 3, 4, 4, 4, 4, 5, 5, 6, 6],
            "wide": 0.0,
            "jitter": 0.0,
        }
    )

    def wd(w):
        return 12 * (3 / np.asarray(w)) ** 2

    g["f"] = wd(g.wl) + 200 * planck(g.wl, 1400)
    q = shape(g, wd, {i: 0.02 for i in range(1, 7)})
    assert q["T"] == 1400 and abs(q["R"]) < 1e-9 and q["change"] < 1e-8
    g["f"] += 110 * planck(g.wl, 700)
    q = shape(g, wd, {i: 0.02 for i in range(1, 7)})
    assert q["R"] > 0.15 and q["change"] > 120 and q["two"] < 1e-8
    for temp in [500, 525, 550, 575]:
        g["f"] = wd(g.wl) + 200 * planck(g.wl, temp)
        assert shape(g, wd, floor)["change"] == 0.0
    assert not field.empty and set(floor) == set(range(1, 7))


def tails(base, moved, trial):
    """One exact inclusive upper tail per injected subset, midranks for ties."""
    ranks = np.broadcast_to(base, (len(trial), len(base))).copy()
    np.put_along_axis(ranks, trial, moved[trial], axis=1)
    # A lost response is a failed recovery, never an artificially small p.
    lost = ~np.isfinite(ranks).all(axis=1)
    ranks[lost] = 0
    ranks = (2 * rankdata(ranks, axis=1)).astype(int)
    observed = np.take_along_axis(ranks, trial, axis=1).sum(axis=1)
    patterns, group = np.unique(np.sort(ranks, axis=1), axis=0, return_inverse=True)
    p = np.ones(len(trial))
    for i, pattern in enumerate(patterns):
        null = np.sort(pattern[trial].sum(axis=1))
        sel = group.ravel() == i
        p[sel] = (len(null) - np.searchsorted(null, observed[sel])) / len(null)
    assert np.all(p[lost] == 1)
    return p


def eruption_colour(obj):
    """Retrospective check on the known WD 0145+234 eruption, after Wang et al."""
    from spectra import wise

    w = wise(obj["stars"]["0145+234"])
    w = w[w.mission == "signed"].dropna(subset=["f1", "f2", "e1", "e2"])
    before = w[w.mjd < 58200]
    high = w[w.mjd.between(58200, 58800)]
    assert len(before) == 8 and len(high) == 3 and not (w.multiple > 0).any()
    ratio = (high.f1 - before.f1.median()) / (high.f2 - before.f2.median())
    # Push each flux by three reported errors in the adverse direction,
    # even allowing the two reference bands to use different quiet visits.
    den = high.f2 + 3 * high.e2 - (before.f2 - 3 * before.e2).min()
    lower = (high.f1 - 3 * high.e1 - (before.f1 + 3 * before.e1).max()) / den
    assert (den > 0).all()
    predictions = {}
    for temp in [700, 1115, 1950]:
        flux = []
        for pivot, rsr in zip([3.3526, 4.6028], obj["response"], strict=True):
            lam, tr = np.array(rsr).T
            weight = tr / lam * np.gradient(lam)
            # Same photon response and Rayleigh-Jeans convention as convolve().
            flux.append((weight @ planck(lam, temp)) / (weight @ (pivot / lam) ** 2))
        predictions[temp] = flux[0] / flux[1]
    np.testing.assert_allclose(ratio, [1.277, 1.138, 0.910], atol=0.0005)
    assert min(lower) > 0.63 and 0.489 < predictions[700] < 0.491
    print("WD 0145+234 W1/W2 differences", ratio.tolist(), "stress minima", lower.tolist(),
          "Planck colours", predictions)


def injections(obj, prepared, stars, temp=700.0):
    """Entire conditional pool. Evaluate both statistics in each assignment."""
    from itertools import combinations

    _x, floor, _screen, _field, spectra, _hist, _syn, _quiet = prepared
    n = int((stars.group == "case").sum())
    controls = stars.index[stars.group == "control"].tolist()
    if n < 3 or len(controls) < 10:
        return {}
    base = stars.loc[controls, ["R", "change"]].values
    trial = np.array(list(combinations(range(len(controls)), n)))
    stash = {}
    for nm in controls:
        g = spectra[nm]
        _, star = atmosphere(nm, obj["stars"][nm], obj, g)
        stash[nm] = star, [win for _, win in g.groupby("v") if shape(win, star, floor)["gate"] == "ok"]
    out = {}
    for frac in ([0.0, 0.1, 0.25, 0.50, 1.0] if temp == 700 else [0.5, 1.0]):
        moved = []
        lost = 0
        for star, windows in stash.values():
            scores = []
            for win in windows:
                new = win.copy()
                level = win[win.wl >= 4].f.mean()
                new.f += frac * level * planck(win.wl.values, temp) / planck(4.6, temp)
                z = shape(new, star, floor)
                if z["gate"] == "ok":
                    scores.append([z["R"], z["change"]])
                else:
                    lost += 1
            moved.append(np.median(scores, axis=0) if scores else [np.nan, np.nan])
        moved = np.array(moved)
        if frac == 0:
            np.testing.assert_allclose(moved, base)
        p = np.array([tails(x, y, trial) for x, y in zip(base.T, moved.T, strict=True)])
        any_hit = p.min(axis=0) <= 0.025
        r, delta = (p <= 0.05) & any_hit
        assert np.array_equal(any_hit, r | delta)
        # Artificial positive control: add frac to R itself at the first cutoff.
        direct = tails(base[:, 0], base[:, 0] + frac, trial) <= 0.025
        out[frac] = {
            "trials": len(trial),
            "R": int(r.sum()),
            "delta": int(delta.sum()),
            "either": int(any_hit.sum()),
            "direct": int(direct.sum()),
            "lost_windows": lost,
            "median_delta_R": float(np.nanmedian(moved[:, 0] - base[:, 0])),
        }
    return out


def selection(obj, prepared, stars, draws=400):
    """Retrospective selection diagnostic. Condition on the observed error matrices."""
    import warnings

    rng = np.random.default_rng(3081)
    _, floor, _, _, spectra, *_ = prepared
    controls = stars.query("group=='control'")
    print("Control R vs error", spearmanr(controls.R, controls.err))
    simulated = {}
    ungated = {}
    for n in stars.index:
        if stars.loc[n, "group"] == "check":
            continue
        g = spectra[n]
        _, star = atmosphere(n, obj["stars"][n], obj, g)
        windows = []
        warm_only = []
        for _, u in g.groupby("v"):
            # Only replay the windows contributing to the observed comparison.
            if shape(u, star, floor)["gate"] != "ok":
                continue
            u = u[u.wl.between(2, 3.5) | (u.wl >= 4)]
            w = u.wl.values
            short = w <= 3.5
            wd = star(w)
            cov = covariance(u, floor) + np.outer(0.05 * wd, 0.05 * wd)
            Q = planck(w, HOT[:, None])
            j, a, _, _ = single(
                (u.f.values - wd)[short], np.linalg.inv(cov[short][:, short]), Q[:, short]
            )
            f = wd + a * Q[j] + rng.standard_normal((draws, len(w))) @ np.linalg.cholesky(cov).T
            # Refit the short side and reapply BOTH S/N gates in every draw.
            z = Q[:, short] @ np.linalg.inv(cov[short][:, short])
            den = (z * Q[:, short]).sum(axis=1)
            sn = (f - wd)[:, short] @ z.T / np.sqrt(den)
            idx = sn.argmax(axis=1)
            sig = np.maximum(0, sn.max(axis=1))
            m = wd + (sig / np.sqrt(den[idx]))[:, None] * Q[idx]
            det = u.det.values
            r = np.mean([(f / m - 1)[:, (~short) & (det == k)].mean(axis=1) for k in [5, 6]], axis=0)
            keep = (sig >= 3) & (f[:, ~short].sum(axis=1) >= 5 * np.sqrt(cov[~short][:, ~short].sum()))
            warm_only.append(np.where(sig >= 3, r, np.nan))
            windows.append(np.where(keep, r, np.nan))
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="All-NaN slice encountered")
            simulated[n] = np.nanmedian(windows, axis=0)
            ungated[n] = np.nanmedian(warm_only, axis=0)
    t = pd.DataFrame(simulated)
    for group in ("case", "control"):
        sample = t[stars.index[stars.group == group]]
        before = pd.DataFrame(ungated)[sample.columns]
        print(
            "Selected null",
            group,
            draws,
            "median R before/after",
            before.median(axis=1).median(),
            sample.median(axis=1).median(),
            "mean of within-draw means before/after",
            before.mean(axis=1).mean(),
            sample.mean(axis=1).mean(),
            "median N",
            sample.count(axis=1).median(),
        )
    print("WD 2207+121 retained", t["2207+121"].count(), "/", draws)


def ledger(obj, prepared, windows, stars, b, c):
    x, _floor, screen, _field, _spectra, hist, _syn, quiet = prepared
    rows = []
    for n, s in obj["stars"].items():
        g = x[n]
        q = windows[windows.wd == n]
        flags = "|".join(f"{i}:{j}" for i, j in zip(q.v, q.gate))
        row = dict(
            wd=n,
            dr3=ROSTER.loc[n, "dr3"],
            group=ROSTER.loc[n, "group"],
            crowded=ROSTER.loc[n, "crowded"],
            exposures=len(s["exposures"]["data"]),
            usable=len(g),
            edge_psf=int(g.truncated.sum()),
            fullsample_frames=int((g.fullsample > 0).sum()),
            finast_nonzero=int((g.finast != 0).sum()),
            max_close=int(g.nclose.max()),
            paired=int(g.pair.sum() // 2),
            IRAC=len(s["spitzer"]["data"]),
            quiet=n in quiet,
            nearest=s["nearest"],
            **screen.loc[n].to_dict(),
            window_gates=flags,
            photosphere_K=q.teff.median(),
        )
        if n in stars.index:
            row.update(stars.loc[n, ["R", "err", "T", "change", "visits"]].to_dict())
        for k in [1, 2]:
            h = hist[n][k - 1]
            if h:
                row.update({f"W{k}_{m}": h[m] for m in ["n", "med", "last", "peak", "start", "stop"]})
            p = b[(b.wd == n) & (b.band == k)]
            if not p.empty:
                row.update(
                    {
                        f"W{k}_{m}": "|".join(f"{v:.4f}" for v in p[m])
                        for m in [
                            "mjd",
                            "lo",
                            "hi",
                            "flux",
                            "err",
                            "zlast",
                            "zmax",
                            "family_p",
                            "threshold_ratio",
                        ]
                    }
                )
                row[f"W{k}_windows"] = "|".join(str(int(v)) for v in p.v)
                row[f"W{k}_baseline_yr"] = (p.mjd.max() - p.start.min()) / 365.25
                row["B_gate"] = "eligible" if p.clean.all() else "crowded or unresolved"
        for rule in ["frozen", "common"]:
            subset = c[(c.wd == n) & (c.rule == rule)]
            row[f"C_{rule}"] = bool(subset.eligible.any())
            row[f"trigger_{rule}"] = bool(subset.trigger.any())
            for r in subset.itertuples():
                key = f"{rule}_D{r.det}"
                row[key + "_visits"] = f"{r.v0}:{r.v1}"
                row[key + "_z"] = r.z
                row[key + "_floor"] = r.threshold_fraction
        rows.append(row)
    return pd.DataFrame(rows).sort_values("wd", key=lambda x: x.str.lstrip("J")).reset_index(drop=True)


def run(only_cal=False):
    obj = load()
    identity(obj)
    prepared = prepare(obj)
    x, floor, _screen, _field, _spectra, _hist, _syn, _quiet = prepared
    diagnostic(x)
    audit(obj, prepared)
    benchmark(prepared)
    print("Final detector floors", floor)
    print(
        "Red-screen passes with high short-side correlation",
        _screen.query("blend_ok and short_corr>0.8").index.tolist(),
    )
    print("Frames within 3.2 pixels of edge", sum(int(d.truncated.sum()) for d in x.values()))
    print("Calibration checks complete")
    if only_cal:
        return
    windows, stars = evaluate(obj, prepared)
    print("Primary", tests(stars))
    print("Gate counts", windows.gate.value_counts().to_dict())
    print(
        "Retrospective all-detector correlation gate",
        tests(stars[stars.index.isin(_screen.index[_screen.short_corr < 0.8])]),
    )
    print("Uncrowded", tests(stars[stars.crowded == 0]))
    print(
        "Retrospective precision subset",
        tests(
            pd.concat(
                [stars.query("group=='case'"), stars.query("group=='control'").nsmallest(10, "err")]
            )
        ),
    )
    for k in ["paired", "double", "catalog", "optical", "switch"]:
        _, v = evaluate(obj, prepared, k)
        print(k, tests(v))
    selection(obj, prepared, stars)
    eruption_colour(obj)
    for temp, hits in [(700, [3393, 7090]), (1115, [795, 911]), (1950, [9652, 13399])]:
        power = injections(obj, prepared, stars, temp)
        print("Power", temp, power)
        assert [power[f]["either"] for f in (0.5, 1.0)] == hits
    b = changes(obj, prepared)
    c, fits = states(obj, prepared)
    print("Historic comparisons", len(b), b.clean.sum(), b[b.flag][["wd", "v", "band", "z", "family_p"]])
    print(
        "Baseline medians",
        ((b.groupby(["wd", "band"]).mjd.max() - b.groupby(["wd", "band"]).start.min()) / 365.25)
        .groupby("band")
        .median()
        .to_dict(),
    )
    print("B floor", b[b.clean].groupby("band").threshold_ratio.median().to_dict())
    cases = ROSTER.index[ROSTER.group == "case"]
    print("Case B floors", b[b.wd.isin(cases)].groupby(["wd", "band"]).threshold_ratio.median().to_dict())
    for rule, q in c[c.clean].groupby("rule"):
        print(
            "C",
            rule,
            len(q),
            q[q.eligible].wd.nunique(),
            "eligible",
            q[q.trigger].wd.nunique(),
            "triggers",
            "largest",
            q.loc[q.z.abs().idxmax(), ["wd", "det", "z"]].to_dict(),
            "floors",
            q.groupby("det").threshold_fraction.median().to_dict(),
            "cases",
            q[q.wd.isin(cases)].threshold_fraction.agg(["min", "max"]).to_dict(),
        )
    common = c[c.rule == "common"]
    assert not common.duplicated(["wd", "det"]).any()
    assert (common.groupby("wd")[["v0", "v1"]].nunique() == 1).all().all()
    assert set(c.query("eligible and rule=='frozen'").wd) <= set(common[common.eligible].wd)
    assert (
        (b.threshold_ratio[b.med > 0] < b.flux[b.med > 0] / b.med[b.med > 0]) == (b.z[b.med > 0] > 3)
    ).all()
    print("State triggers", fits)
    table = ledger(obj, prepared, windows, stars, b, c)
    return obj, prepared, windows, stars, b, c, fits, table


def export(path, result):
    from figure import draw

    obj, (_x, floor, _screen, field, spectra, _hist, syn, _quiet), windows, _stars, b, c, fits, table = (
        result
    )
    path.mkdir(exist_ok=True, parents=True)

    def save(key, t):
        t.to_csv(path / (key + ".csv"), index=False, float_format="%.11g")

    for tag in ["exposures", "spitzer", "history", "published_bins"]:
        save(
            tag,
            pd.concat([expand(s[tag]).assign(wd=n) for n, s in obj["stars"].items()], ignore_index=True),
        )
    save(
        "seip",
        pd.concat(
            [pd.DataFrame(s["seip"]).assign(wd=n) for n, s in obj["stars"].items()], ignore_index=True
        ),
    )
    save("stars", table)
    save("field", field)
    save("spectral_tests", windows)
    save("state_tests", c)
    save(
        "WISE_predictions",
        syn.merge(b, how="left", on=["wd", "v", "band", "mjd", "lo", "hi"], suffixes=("_raw", "_cal")),
    )
    save(
        "astrometry",
        pd.concat(
            [
                pd.DataFrame(s[k]).assign(wd=n, release=k)
                for n, s in obj["stars"].items()
                for k in ["dr3", "dr4"]
            ]
        ),
    )
    (path / "triggers.json").write_text(json.dumps(fits, indent=2, allow_nan=False) + "\n")
    rows = []
    for n, g in spectra.items():
        _, star = atmosphere(n, obj["stars"][n], obj, g)
        for v, p in g.groupby("v"):
            win = windows[(windows.wd == n) & (windows.v == v)].iloc[0]
            lam = p.wl.values
            rows.append(
                p.assign(
                    wd=n,
                    err=np.sqrt(covariance(p, floor).diagonal()),
                    star=star(lam),
                    forecast=star(lam) + win.amp * planck(lam, win["T"]),
                )
            )
    save("spectra", pd.concat(rows))
    draw(path / "disks.png", result)


def main():
    from pathlib import Path

    p = argparse.ArgumentParser()
    p.add_argument("--calibrate", action="store_true")
    p.add_argument("--export", type=Path)
    p.add_argument("--write", action="store_true", help="regenerate the tracked ledger and figure")
    args = p.parse_args()
    print("Atlas SHA-256", hashlib.sha256(FILE.read_bytes()).hexdigest())
    results = run(args.calibrate)
    if args.calibrate:
        return
    table = results[-1]
    assert len(table) == 52 and table.wd.is_unique
    if args.write:
        from figure import draw

        table.to_csv("ledger.csv", index=False, float_format="%.9g", lineterminator="\n")
        draw("disks.png", results)
    expected = pd.read_csv(
        "ledger.csv",
        dtype={
            k: str
            for k in table.columns
            if table[k].dtype == "object" or isinstance(table[k].dtype, pd.StringDtype)
        },
    )
    # Singleton packed lists can look numeric to a CSV parser.
    for k in expected.columns:
        if table[k].dtype == "object":
            expected[k] = expected[k].astype("string")
            table[k] = table[k].astype("string")
    pd.testing.assert_frame_equal(table, expected, check_dtype=False, rtol=1e-6, atol=1e-6)
    if args.export:
        export(args.export, results)
    print("Verified 52 records and all eligibility and score columns.")


if __name__ == "__main__":
    main()
