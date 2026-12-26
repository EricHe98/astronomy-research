"""Replay the complete audit, generate the decision ledger and redraw the figure."""

import argparse
import hashlib
import json

import numpy as np
import pandas as pd

from bundle import FILE, ROSTER, expand, load
from calibrate import diagnostic
from model import atmosphere, evaluate, planck, shape, tests
from spectra import audit, prepare
from states import changes, states


def identity(obj):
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
    u = obj["stars"]["J2100+2122"]["signed"]
    assert u["flags"] == {"0,1": 50, "0,2": 228, "0,3": 9}
    # Regression cases include complete ties. A midrank is counted inclusively.
    a = pd.DataFrame(
        {"group": ["case"] * 3 + ["control"] * 10, "R": np.arange(13)[::-1], "change": [0] * 13}
    )
    assert tests(a)[0]["tail"] == 1 and tests(a)[1]["p"] == 1


def benchmark(prepared):
    _x, floor, screen, field, _spectra, hist, syn, quiet = prepared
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
    assert not field.empty and set(floor) == set(range(1, 7))


def injections(obj, prepared, stars):
    # Conditional power on the clean measurable pool. Add a physical 700 K
    # spectrum before refitting. Each trial substitutes different control
    # stars for cases. It is not an independent confirmation of an excess.
    _x, floor, _screen, _field, spectra, _hist, _syn, _quiet = prepared
    n = int((stars.group == "case").sum())
    controls = stars.index[stars.group == "control"].tolist()
    if n < 3 or len(controls) < 10:
        return {}
    base = stars.loc[controls].R.values
    # Exact permutation null for distinct ranks. Compute the critical U
    # once, rather than invoking an asymptotic approximation inside the loop.
    ranks0 = np.arange(len(controls))
    import itertools

    rank_sums = np.fromiter((sum(j) for j in itertools.combinations(ranks0, n)), dtype=int)
    cut = np.flatnonzero(np.cumsum(np.bincount(rank_sums)[::-1])[::-1] / len(rank_sums) <= 0.025)
    if not len(cut):
        return {}
    lower = int(cut[0]) - n * (n - 1) // 2
    # Retrospective precision check, enumerate the complete conditional
    # population instead of a random subset of labelings.
    trial = np.array(list(itertools.combinations(ranks0, n)))
    used = np.zeros((len(trial), len(controls)), bool)
    np.put_along_axis(used, trial, True, axis=1)
    ref = np.where(~used)[1].reshape(len(trial), -1)

    def power(values):
        v = np.asarray(values)[trial]
        u = (v[:, :, None] > base[ref][:, None, :]).sum(axis=(1, 2))
        return (int(((u >= lower) & np.isfinite(v).all(axis=1)).sum()), len(trial))

    out = {}
    for frac in [0.0, 0.1, 0.25, 0.50, 1.0]:
        r = []
        for nm in controls:
            g = spectra[nm]
            _, star = atmosphere(nm, obj["stars"][nm], obj, g)
            s = []
            for _, win in g.groupby("v"):
                if shape(win, star, floor)["gate"] != "ok":
                    continue
                new = win.copy()
                level = win[win.wl >= 4].f.mean()
                new.f += frac * level * planck(win.wl.values, 700.0) / planck(4.6, 700.0)
                z = shape(new, star, floor)
                if z["gate"] == "ok":
                    s.append(z["R"])
            r.append(np.median(s) if s else np.nan)
        # The score-only perturbation is an idealized positive control.
        # It is neither a physical emission spectrum nor evidence of a flare.
        out[frac] = {
            "700K": power(r),
            "shift": power(base + frac),
            "median_delta_R": np.nanmedian(np.asarray(r) - base),
        }
    return out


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
                        for m in ["mjd", "flux", "err", "zlast", "zmax", "family_p"]
                    }
                )
                row[f"W{k}_baseline_yr"] = (p.mjd.max() - p.start.min()) / 365.25
                row["B_gate"] = "eligible" if p.clean.all() else "crowded or unresolved"
        for k in [4, 5, 6]:
            p = c[(c.wd == n) & (c.det == k)]
            if len(p):
                row[f"D{k}_z"] = p.z.iloc[0]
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
    print("Calibration checks complete")
    if only_cal:
        return
    windows, stars = evaluate(obj, prepared)
    print("Primary", tests(stars))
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
    print("Power", injections(obj, prepared, stars))
    b = changes(obj, prepared)
    c, fits = states(obj, prepared)
    print("Historic comparisons", len(b), b.clean.sum(), b[b.flag][["wd", "v", "band", "z", "family_p"]])
    print("State fits", fits)
    table = ledger(obj, prepared, windows, stars, b, c)
    return obj, prepared, windows, stars, b, c, fits, table


def export(path, result):
    from figure import draw
    from spectra import covariance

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
        syn.merge(b, how="left", on=["wd", "v", "band", "mjd"], suffixes=("_raw", "_cal")),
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
    (path / "held_out.json").write_text(json.dumps(fits, indent=2, allow_nan=False) + "\n")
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
