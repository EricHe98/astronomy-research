"""Physical scale and stratified injection experiment, independent of trigger rank."""

import json
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from calibrate import plan
from hunt import frozen, lookup, rows, save
from inject import HEIGHT, inject
from orbits import GM, RSUN, C, P, parent
from pulse import decide, scan


def stellar(secondary=False):
    from orbits import tap

    prefix = "extra_" if secondary else ""
    f = P / (prefix + "flame.csv")
    if not f.exists():
        ids = sorted(parent("secondary" if secondary else "primary").source_id)
        frames = []
        for i in range(0, len(ids), 1000):
            frames.append(tap("flame", ids[i : i + 1000], prefix + f"mass_{i}"))
        pd.concat(frames).to_csv(f, index=False)
    tab = pd.read_csv(f).set_index("source_id")
    assert tab.index.is_unique
    return tab


def lens(o, m, r):
    # Negligible companion light and i=90 degrees, solar units.
    f = o["fm"]
    lo = 0.0
    hi = 10.0
    for _ in range(50):
        q = (lo + hi) / 2
        if q**3 / (m + q) ** 2 < f:
            lo = q
        else:
            hi = q
    a = (GM * (m + q) * (o["period"] * 86400 / (2 * np.pi)) ** 2) ** (1 / 3) / RSUN
    e = o["e"]
    w = o["omega"]
    dist = a * (1 - e * e) / (1 + e * np.sin(w))
    re = np.sqrt(4 * GM * q * dist / (C * C * RSUN))
    rw = 0.0112 * np.sqrt((1.44 / q) ** (2 / 3) - (q / 1.44) ** (2 / 3)) if q < 1.44 else np.nan
    duration = o["period"] * r / (np.pi * a) * np.sqrt(1 - e * e) / (1 + e * np.sin(w))
    return dict(
        m1=m,
        r1=r,
        m2=q,
        a=a,
        sep=dist,
        re=re,
        rwd=rw,
        duration=duration,
        prob=min(1.0, r / dist),
        ppt=1000 * (2 * re**2 - rw**2) / r**2,
    )


def params(o, tab):
    sid = o["id"]
    if sid in tab.index:
        row = tab.loc[sid]
        if (
            np.isfinite(row.mass_flame + row.radius_flame)
            and min(row.mass_flame, row.radius_flame) > 0
        ):
            return lens(o, row.mass_flame, row.radius_flame)
    return lens(o, o["mass"], o["radius"])


def shoulders(curves, fit):
    """Retrospective polarity diagnostic. Never shift or refit the event."""
    dif = []
    wt = []
    for event in fit["events"]:
        c = curves[event["sector"]]
        x = (c.t - event["t"]) / fit["width"]
        regions = [(-2.5, -0.75), (-0.5, 0.5), (0.75, 2.5)]
        y = [c.y[(x >= a) & (x < b)] for a, b in regions]
        if min(map(len, y)) < 2:
            continue
        left, center, right = map(np.median, y)
        dif.append([center - left, center - right])
        wt.append(event["se"] ** -2)
    return np.average(dif, axis=0, weights=wt).tolist() if dif else [None, None]


def polarity(d, v, data, verify):
    contrasts = shoulders(data, d) + shoulders(verify, v)
    ok = all(k is not None and k > 0 for k in contrasts)
    return dict(
        contrasts=contrasts,
        above_both=ok,
        balanced=ok and min(contrasts[:2]) >= d["ppt"] / 3 and min(contrasts[2:]) >= v["ppt"] / 3,
    )


def subsample(group):
    # Randomized without reference to the photometry, includes failures and all field types.
    n = 512 if group == "dwarf" else 256
    return (
        np.random.default_rng(392156 if group == "dwarf" else 392157)
        .choice(sorted(rows(group)), n, replace=False)
        .tolist()
    )


def run_cohort(group):
    tab = stellar()
    roster = plan()
    work = P / ("recovery_" + group)
    work.mkdir(exist_ok=True)

    def one(sid):
        path = work / f"{sid}.json"
        if not frozen(sid, group).exists():
            return
        if path.exists() and not any(json.loads(path.read_text())["errors"]):
            return
        orig = json.loads(frozen(sid, group).read_text())
        if (
            orig["fit"]
            and orig["fit"]["snr"] >= 4
            and not (P / f"{group}_V" / f"{sid}.json").exists()
        ):
            return
        o = roster[str(sid)]
        physical = params(o, tab)
        tic = orig["tic"]
        data, fail = lookup(o, tic, "D", orig)
        ref = P / f"{group}_V" / path.name
        prev = json.loads(ref.read_text()) if ref.exists() else None
        verify, missing = lookup(o, tic, "V", prev if prev and "joint" in prev else None)
        rng = np.random.default_rng(sid)
        out = dict(
            id=sid,
            errors=[fail, missing],
            inputs=[v.meta for v in verify.values()],
            injected=[],
            null=[],
        )
        for j in range(3):
            # Scramble entire ephemeris, with a common offset, unrelated to the adopted phase.
            shift = rng.choice([-1, 1]) * rng.uniform(
                0.1 * o["period"], min(0.4 * o["period"], max(10, 0.15 * o["period"]))
            )
            d = scan(o, data, "D", shift=shift)
            v = scan(o, verify, "V", d, shift=shift) if d else None
            passed = decide(d, v)["passed"]
            out["null"].append(
                [
                    bool(d and v),
                    bool(d and d["snr"] >= 4),
                    passed,
                    passed and polarity(d, v, data, verify)["balanced"],
                ]
            )
            # Perturb the orbit, source and chord. Include draws falling outside search support.
            delta = rng.multivariate_normal([0.0, 0.0], o["cov"])
            b = rng.uniform()
            u = rng.uniform(0.4, 0.8)
            rr = physical["r1"] * np.exp(rng.normal(0, 0.12))
            mm = physical["m1"] * np.exp(rng.normal(0, 0.12))
            model = lens(o, mm, rr)
            duration = model["duration"]

            def modelcurves(data, part, height):
                return {
                    s: inject(
                        curve,
                        [
                            o["tc"] + delta[0] + k * (o["period"] + delta[1])
                            for sec, k, p in o["events"]
                            if s == sec and p == part
                        ],
                        height,
                        duration,
                        b,
                        u,
                    )
                    for s, curve in data.items()
                }

            result = []
            for height in HEIGHT + [model["ppt"]]:
                if not np.isfinite(height) or height <= 0:
                    result.append([False, False, False, False])
                    continue
                mock = modelcurves(data, "D", height)
                d = scan(o, mock)
                fired = bool(d and d["snr"] >= 4)
                other = modelcurves(verify, "V", height) if fired else {}
                v = scan(o, other, "V", d) if fired else None
                passed = decide(d, v)["passed"]
                correct = passed and all(
                    abs(d["dt"] - delta[0] + e["cycle"] * (d["dp"] - delta[1]))
                    < duration * np.sqrt(1 - b * b) / 2
                    for e in d["events"] + v["events"]
                )
                result.append(
                    [
                        fired,
                        passed,
                        bool(correct),
                        bool(correct and polarity(d, v, mock, other)["balanced"]),
                    ]
                )
            out["injected"].append(
                dict(
                    results=result,
                    geometric=model["prob"],
                    signal=model["ppt"] if np.isfinite(model["ppt"]) else None,
                )
            )
        save(path, out)

    with ThreadPoolExecutor(3) as ex:
        list(ex.map(one, subsample(group)))
    print("cohort", group, len(list(work.glob("*.json"))), flush=True)


if __name__ == "__main__":
    run_cohort(sys.argv[1])
