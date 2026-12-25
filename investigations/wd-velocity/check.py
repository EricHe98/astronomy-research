"""Enforce frozen tests, report missed and ambiguous orbits, summarize by star."""

import json
import sys

import numpy as np
import pandas as pd
from archive import LEGACY, LONG, P, sha, tag
from controls import mmt
from scipy.stats import chi2
from timing import calibrate, orbit, pairs, screen, valid


def coverage(q):
    x = valid(q)
    t = x.t.to_numpy()
    i, j = pairs(x)
    return any(np.sum(abs(t - (t[left] + t[r]) / 2) < 10800) >= 3 for left, r in zip(i, j))


def review(q, scale):
    z = screen(q, scale)
    z.update(eligible=coverage(q), timed=False, stable=False)
    if not z["alert"]:
        return z
    a = orbit(q, scale)
    if not a:
        return z
    z.update(a)
    if a["gap"] < 12 or z["good"] < 5 or z["reverse"] < 2 or a["dof"] < 1:
        return z
    if chi2.sf(a["chi"], a["dof"]) < 0.01:
        return z
    z["timed"] = True
    x = valid(q)
    tests = [orbit(x.drop(index=i), scale) for i in x.index]
    z["delete_min"] = min((m.get("gap", 0) for m in tests))
    z["stable"] = z["delete_min"] > 1e-5
    return z


def summary(pilot, q, scale):
    ctl = q[q["set"] == "control"]
    null = pilot.loc[pilot.tag.isin(ctl.tag)]
    c = [screen(d, scale) | dict(eligible=coverage(d)) for _, d in null.groupby("tag")]
    n = sum(row["eligible"] for row in c)
    false = sum(row["alert"] for row in c)
    from scipy.stats import beta

    print("control alerts and eligible", false, n)
    bench = {}
    for cat, x in mmt():
        bench[cat] = orbit(x, coherent=True)
    legacy = pd.read_csv(P / "legacy_measured.csv")
    raw = {f: screen(legacy.loc[legacy.tag == tag(f)], scale) for f in LEGACY}
    slower = {str(k): review(pilot.loc[pilot.tag == tag(k)], scale) for k in LONG}
    z = []
    for (key, j), x in pd.read_csv(P / "injected.csv").groupby(["tag", "trial"]):
        a = review(x, scale)
        p = x.period.iloc[0]
        z.append(
            dict(tag=key, trial=int(j), p=p, correct=abs(a.get("best", 0) / p - 1) < 0.05, **a)
        )
    tab = pd.DataFrame(z)
    assert len(tab) == 720
    tab.to_csv(P / "detail.csv", index=False, lineterminator="\n")
    by = {}
    for label, sel in [
        ("30-50", [0, 1]),
        ("70-160", [2]),
        ("160-360", [3]),
        ("18-30", [4]),
        ("50-60", [5]),
    ]:
        u = tab[tab.trial.isin(sel)]
        y = u.groupby("tag").alert.mean().to_numpy()
        rng = np.random.default_rng(410701)
        boot = y[rng.integers(len(y), size=(10000, len(y)))].mean(axis=1)
        by[label] = dict(
            n=len(u),
            eligible=int(u.eligible.sum()),
            alert=int(u.alert.sum()),
            preferred_fast=int((u.best < 60).sum()),
            period_within5pc=int(u.correct.sum()),
            gap12=int((u.gap >= 12).sum()),
            timed=int(u.timed.sum()),
            stable=int(u.stable.sum()),
            stable_correct=int((u.correct & u.stable).sum()),
            star_bootstrap=np.quantile(boot, [0.025, 0.975]).tolist(),
        )
        print(label, by[label])
    z = by["30-50"]
    assert all(
        abs(bench[tag(k)]["best"] / p - 1) < 0.05
        for k, p in [("1103.2354", 39.10), ("1109.6339", 39.8)]
    )
    assert any(row["alert"] for row in raw.values()) and any(
        row["alert"] for row in slower.values()
    )
    assert (
        not any(row["stable"] for row in slower.values())
        and false / n <= 0.05
        and z["alert"] / z["eligible"] >= 0.30
    )
    return dict(
        null=dict(
            total=len(c), eligible=n, alerts=false, upper95=beta.ppf(0.95, false + 1, n - false)
        ),
        mmt=bench,
        legacy=raw,
        known_long=slower,
        injections=by,
    )


def main(mode):
    q = pd.read_parquet(P / "sample.parquet")
    p = pd.read_csv(P / "pilot_measured.csv")
    cal = calibrate(p, q.loc[q["set"] == "control", "tag"])
    z = summary(p, q, cal["scale"])
    z["calibration"] = cal
    files = [
        "legacy.tsv",
        "pilot.tsv",
        "legacy_measured.csv",
        "pilot_measured.csv",
        "injected.csv",
        "pilot_scores.csv",
        "recovery.csv",
        "detail.csv",
        "1103.2354.pdf",
        "1109.6339.pdf",
    ]
    if mode == "hunt":
        y = pd.read_csv(P / "hunt_measured.csv")
        sample = q[q["set"] == "hunt"]
        assert sorted(y.file.unique()) == sorted(sample.FILE)
        assert not y.duplicated(["tag", "file", "exp"]).any()
        rows = [dict(tag=key, **review(x, cal["scale"])) for key, x in y.groupby("tag")]
        panel = pd.DataFrame(rows)
        full = panel.merge(
            sample[
                ["tag", "sdss_id", "source_id", "ra", "dec", "phot_g_mean_mag", "mass_H", "teff_H"]
            ].drop_duplicates(),
            validate="1:1",
        )
        full.to_csv(P / "outcomes.csv", index=False, lineterminator="\n")
        old = pd.read_csv(P / "hunt_scores.csv")
        assert old.loc[old.alert, "tag"].tolist() == panel.loc[panel.alert, "tag"].tolist()
        files += ["hunt.tsv", "hunt_measured.csv", "hunt_scores.csv", "outcomes.csv"]
        z["hunt"] = dict(
            stars=len(rows),
            eligible=int(panel.eligible.sum()),
            good_velocities=int(y.good.sum()),
            integrations=len(y),
            files=len(sample),
            slots=int(sample.n.sum()),
            alerts=int(panel.alert.sum()),
            timed=int(panel.timed.sum()),
            stable=int(panel.stable.sum()),
        )
        print(z["hunt"])
    z["hashes"] = {name: sha(P / name) for name in files}
    path = P / ("verified_" + mode + ".json")
    path.write_text(
        json.dumps(z, indent=2, allow_nan=False, default=lambda v: v.item()) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(sha(path))


if __name__ == "__main__":
    main(sys.argv[1])
