"""Offline, standard-library audit of the survey decision ledger and sensitivity."""

import csv
import gzip
import hashlib
import json
import math
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILE = HERE / "evidence.json.gz"
LEVELS = ["0.2", "0.4", "0.7", "1.0", "1.5", "physical", "geometry"]
PRIMARY = ("dwarf", "other")
FROZEN = "e1907e7c9d06e953948212e66131c5b8d57e5ed07da1db92ea2ca8bcbccacf7a"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def raw_manifest():
    return (HERE / "split.csv").read_text().encode()


def close(a, b):
    assert math.isclose(a, b, abs_tol=2e-8, rel_tol=1e-9), (a, b)


def lower_rate(r, n, alpha):
    # Invert the bounded-mean Chernoff inequality once per independent target.
    # A single target contributes the average of all of its repeats, in [0,1].
    if r == 0:
        return 0.0
    lo, hi = 0.0, r
    for _ in range(75):
        p = (lo + hi) / 2
        divergence = r * math.log(r / p)
        if r < 1:
            divergence += (1 - r) * math.log((1 - r) / (1 - p))
        if n * divergence > -math.log(alpha):
            lo = p
        else:
            hi = p
    return lo


def upper_count(k, alpha=0.025):
    # Chernoff lower tail for a sum of independent, non-identical indicators.
    # No background is subtracted, including clearly displaced eclipses.
    if k == 0:
        return -math.log(alpha)
    lo, hi = float(k), 2 * k + 100.0
    for _ in range(70):
        mu = (lo + hi) / 2
        if mu - k - k * math.log(mu / k) < -math.log(alpha):
            lo = mu
        else:
            hi = mu
    return hi


def rates(stars, groups=PRIMARY, balanced=False):
    # Pointwise limits, conditional on the amplitude, nuisance draws and selection.
    nobs = Counter()
    exposure = [0.0] * 7
    low = [0.0] * 7
    key = 3 if balanced else 2
    stats = {}
    for group in groups:
        cohort = [r for r in stars.values() if r["group"] == group]
        sims = [r["simulation"] for r in cohort if "simulation" in r]
        totals = [0.0] * 7
        null = [0] * 4
        for r in cohort:
            if r.get("V", {}).get("joint", {}).get("passed"):
                nobs["all"] += 1
                if r["audit"]["symmetry"]["balanced"]:
                    nobs["balanced"] += 1
        for s in sims:
            assert len(s["injected"]) == len(s["null"]) == 3
            for row in s["null"]:
                for i, a in enumerate(row):
                    null[i] += int(a)
            for row in s["injected"]:
                assert 0 <= row["geometric"] <= 1
                for i, (fired, passed, correct, bal) in enumerate(row["results"]):
                    assert fired >= passed >= correct >= bal
                    totals[i] += row["results"][i][key]
                totals[6] += row["geometric"] * row["results"][-1][key]
        n = len(sims)
        N = len(cohort)
        assert n > 0
        stats[group] = dict(N=N, stars=n, shifts=null, recoveries=totals)
        for i, z in enumerate(totals):
            rate = z / (3 * n)
            exposure[i] += N * rate
            low[i] += N * lower_rate(rate, n, 0.025 / len(groups))
    k = nobs["balanced" if balanced else "all"]
    mu = upper_count(k)
    return dict(
        count=k,
        count_upper=mu,
        strata=stats,
        sensitivity={
            h: dict(
                eff=exposure[i], lower=low[i], upper_fraction=mu / low[i] if low[i] > mu else None
            )
            for i, h in enumerate(LEVELS)
        },
    )


def sensitivity_tables(stars, groups=PRIMARY):
    # >=4 nominal events keeps the design examples (two- and three-event systems)
    # outside this sensitivity analysis. It is still a retrospective subset choice.
    late = {k: r for k, r in stars.items() if len(r["orbit"]["events"]) >= 4}
    return {
        "original": rates(stars, groups, False),
        "balanced": rates(stars, groups, True),
        "four_or_more": rates(late, groups, True),
    }


def physical_reach(stars):
    """Contrast the survey's nominal height with the *same* physical draws."""
    from statistics import median

    hits = []
    for group in PRIMARY:
        draws = [
            (sid, e)
            for sid, r in stars.items()
            if r["group"] == group and "simulation" in r
            for e in r["simulation"]["injected"]
        ]
        signals = [e["signal"] for _, e in draws if e["signal"] is not None]
        hits.extend(sid for sid, e in draws if e["results"][-1][2])
        print(group, len(draws), "physical draws,", len(signals), "finite, median",
              round(median(signals), 4), "ppt,", sum(v >= 1 for v in signals), "at least 1 ppt")
        assert (len(signals), round(median(signals), 4), sum(v >= 1 for v in signals)) == {
            "dwarf": (1535, 0.0994, 29), "other": (753, 0.006, 0)
        }[group]
    assert len(hits) == 9 and len(set(hits)) == 7
    assert all(stars[s]["group"] == "dwarf" and "audit" not in stars[s] for s in hits)
    # Same clock and period uncertainties as the trial generator, propagated
    # to the last planned conjunction. A 1-sigma error larger than the search
    # cap is a warning about lost support, not a veto on individual recoveries.
    long = {s: r for s, r in stars.items() if r["orbit"]["period"] >= 100}
    errors = []
    for r in long.values():
        o = r["orbit"]
        k = max(k for _, k, _ in o["events"])
        (a, b), (c, d) = o["cov"]
        errors.append(24 * math.sqrt(a + (b + c) * k + d * k**2))
    assert (len(long), round(median(errors), 1), sum(t > 48 for t in errors)) == (927, 97.7, 742)
    reach = rates(long)
    assert sum(x["stars"] for x in reach["strata"].values()) == 112
    assert sum(x["recoveries"][3] for x in reach["strata"].values()) == 7
    assert sum(x["recoveries"][5] for x in reach["strata"].values()) == 1
    geo = reach["sensitivity"]["geometry"]["eff"]
    close(geo, 0.0145522916)
    print("100-400 d: 1 physical recovery / 336 trials, geometry-weighted yield", round(geo, 4))


def checkfit(o, r, part):
    events = {(s, k) for s, k, w in o["events"] if w == part}
    sectors = {s for s, k in events}
    meta = r["inputs"]
    assert len(meta) == len({m["sector"] for m in meta})
    used = {m["sector"] for m in meta}
    lost = set(map(int, r["failed"]))
    assert not used & lost and used | lost == sectors
    for m in meta:
        assert re.fullmatch("[0-9a-f]{64}", m["science"]) and 0 < m["n"] <= m["total"]
        assert m["tic"] == r["tic"]
    a = r["fit"]
    if not a:
        return
    assert len({(e["sector"], e["cycle"]) for e in a["events"]}) == len(a["events"]) > 0
    for e in a["events"]:
        k = e["cycle"]
        s = e["sector"]
        assert (s, k) in events and s in used and e["se"] > 0
        close(e["t"], o["tc"] + a["dt"] + k * (o["period"] + a["dp"]))
    den = sum(e["se"] ** -2 for e in a["events"])
    A = sum(e["ppt"] / e["se"] ** 2 for e in a["events"]) / den
    close(a["se"], den**-0.5)
    close(a["ppt"], A)
    close(a["snr"], A * math.sqrt(den))


def joint(d, v, j):
    if not d or not v:
        assert not j["passed"]
        return
    for k in ("width", "dt", "dp"):
        assert d[k] == v[k]
    z = (d["ppt"] - v["ppt"]) / math.hypot(d["se"], v["se"])
    den = sum(a["se"] ** -2 for a in (d, v))
    A = sum(a["ppt"] / a["se"] ** 2 for a in (d, v)) / den
    close(A, j["ppt"])
    close(den**-0.5, j["se"])
    close(z, j["difference_sigma"])
    close(A * math.sqrt(den), j["snr"])
    assert j["passed"] == (d["snr"] >= 4 and v["snr"] >= 3 and abs(z) <= 3 and j["snr"] >= 6)


def check_profiles(audit):
    """Re-evaluate all five saved shapes against both sets of binned measurements."""
    models = audit["models"]
    assert len(models) == 5
    assert {m["name"] for m in models} == {"pulse", "dip", "smooth", "flat", "flare"}
    assert models == sorted(models, key=lambda m: m["cost"])
    for m in models:
        name = m["name"]
        center, width = m.get("center", 0.0), m.get("width", 1.0)
        assert width > 0
        if name == "pulse":
            assert center == 0 and width == 1
        b = m["coeff"]
        if name in ("pulse", "dip", "flare"):
            assert b[-1] >= 0
        cost = 0.0
        for x, y, err, n, sectors in audit["D"] + audit["V"]:
            assert n >= sectors > 0 and err > 0
            model = b[0] + x * b[1]
            if name == "smooth":
                model += sum(c * x**i for i, c in enumerate(b[2:], 2))
            elif name in ("pulse", "dip"):
                left, right = max(x - 0.125, center - width / 2), min(x + 0.125, center + width / 2)
                model += (1 if name == "pulse" else -1) * b[2] * max(0.0, right - left) / 0.25
            elif name == "flare" and x >= center:
                model += b[2] * math.exp((center - x) / width)
            cost += ((model - y) / err) ** 2
        close(cost, m["cost"])


def checkphysics(r):
    # An independent, standard-library computation using Newton iteration
    # instead of the bisection solver in the survey code.
    o = r["orbit"]
    m = r["audit"]["physical"]
    joint = r["V"]["joint"]
    ref = m["model"]
    gm, c, rs = 1.3271244e11, 299792.458, 695700.0
    p, e, w = o["period"], o["e"], o["omega"]

    def geometry(primary):
        q = primary + o["fm"]
        for _ in range(30):
            f = q**3 / (primary + q) ** 2
            q -= (f - o["fm"]) / (f * (3 / q - 2 / (primary + q)))
        close(q**3 / (primary + q) ** 2, o["fm"])
        a = (gm * (primary + q) * (p * 86400 / math.tau) ** 2) ** (1 / 3) / rs
        sep = a * (1 - e**2) / (1 + e * math.sin(w))
        return q, a, sep, 4 * gm * q * sep / (c**2 * rs)

    q, a, sep, re2 = geometry(ref["m1"])
    for val, reported in ((q, "m2"), (a, "a"), (sep, "sep"), (math.sqrt(re2), "re")):
        close(val, ref[reported])
    duration = p * ref["r1"] * math.sqrt(1 - e**2) / (math.pi * a * (1 + e * math.sin(w)))
    close(duration, ref["duration"])
    close(r["D"]["fit"]["width"] / duration, m["width_ratio"])
    if q < 1.44:
        rw2 = 0.0112**2 * ((1.44 / q) ** (2 / 3) - (q / 1.44) ** (2 / 3))
        close(1000 * (2 * re2 - rw2) / ref["r1"] ** 2, ref["ppt"])
    else:
        assert ref["ppt"] is None
    high = geometry(1.5 * ref["m1"])[3]
    ceiling = 3000 * high / (0.65 * ref["r1"]) ** 2
    close(ceiling, m["optimistic_ppt"])
    close(joint["ppt"] * ref["r1"] ** 2 * q / (3000 * re2), m["nominal_separation_min_mass"])
    assert (joint["ppt"] - 3 * joint["se"] > ceiling) == m["overbright"]


def checkstar(r, entry):
    o, d = r["orbit"], r["D"]
    assert entry["source_id"] == str(o["id"]) == str(d["id"]) and entry["group"] == r["group"]
    assert entry["assigned"] == " ".join(f"{w}{s}.{k}" for s, k, w in o["events"])
    assert {w for s, k, w in o["events"]} == {"D", "V"}
    assert len({k for s, k, w in o["events"]}) == len(o["events"])
    f = (
        o["period"]
        / (1 - 1.550519768e-8)
        * 86400
        * o["K"] ** 3
        * (1 - o["e"] ** 2) ** 1.5
        / (math.tau * 1.3271244e11)
    )
    close(f, o["fm"])
    assert (0.04 if o["period"] / (1 - 1.550519768e-8) < 20 else 0.02) <= f <= 0.15
    checkfit(o, d, "D")
    v = r.get("V")
    assert bool(v) == bool(d["fit"] and d["fit"]["snr"] >= 4)
    if v:
        assert d["tic"] == v["tic"] and d["id"] == v["id"]
        assert sha(json.dumps(d, allow_nan=False).encode()) == v["forecast_sha"]
        checkfit(o, v, "V")
        joint(d["fit"], v["fit"], v["joint"])
        assert bool(r.get("audit")) == v["joint"]["passed"]
        if v["joint"]["passed"]:
            checkphysics(r)
            assert r["audit"]["id"] == o["id"] and r["audit"]["tic"] == d["tic"]
            check_profiles(r["audit"])
            c = r["audit"]["symmetry"]
            assert c["balanced"] == (
                all(z is not None and z > 0 for z in c["contrasts"])
                and min(c["contrasts"][:2]) >= d["fit"]["ppt"] / 3
                and min(c["contrasts"][2:]) >= v["fit"]["ppt"] / 3
            )
    if "inspection" in r:
        c = r["inspection"]
        assert c["rv"]["n"] > 15
        assert all(re.fullmatch("[0-9a-f]{64}", item["sap_sha"]) for item in c["public"])
        if d["tic"] in (264171075, 435309638):
            assert all(
                x["sap"]["dip"] < 0 for x in c["public"] if x["sap"] and x["sap"]["dip"] is not None
            )
            assert all(x["loss"] > 0 for x in c["pixels"])
    if "simulation" in r:
        s = r["simulation"]
        assert s["id"] == o["id"]
        assert s["errors"][0] == d["failed"]
        if v:
            assert s["inputs"] == v["inputs"] and s["errors"][1] == v["failed"]


def controls(z):
    frozen = json.loads((HERE / "forecast.json").read_text())
    assert set(z["benchmarks"]) == set(frozen) == {"272090787", "382044802"}
    for tic, b in z["benchmarks"].items():
        assert all(b[k] == v for k, v in frozen[tic].items())
        joint(b["D"], b["V"], b["joint"])
        assert b["joint"]["passed"] and z["controls"][tic]["symmetry"]["balanced"]
        for part in "DV":
            checkfit(
                z["control_orbits"][tic],
                dict(tic=int(tic), inputs=b[part + "_inputs"], failed={}, fit=b[part]),
                part,
            )
    trials = z["calibration"]
    assert len({x["tic"] for x in trials}) == len(trials) == 64
    assert sum(len(t["null"]) for t in trials) == 1024
    assert sum(a for t in trials for a, b in t["null"]) == 85 and not any(
        b for t in trials for a, b in t["null"]
    )
    assert [
        sum(int(ok) for t in trials for h, _, _, ok in t["injected"] if h == float(level))
        for level in LEVELS[:5]
    ] == [3, 17, 51, 71, 85]


def collect(groups=("dwarf", "other"), partial=False, extension=False):
    from calibrate import plan
    from hunt import frozen, rows
    from orbits import TIC, P
    from population import subsample

    roster = plan()

    def read(path):
        return json.loads(path.read_text())

    b = read(P / "benchmark.json")

    def profile(sid):
        return read(P / "audits" / f"{sid}.json")

    result = dict(
        split_sha=sha(raw_manifest()),
        benchmarks=b,
        controls={str(tic): profile(sid) for sid, tic in TIC.items()},
        control_orbits={str(tic): roster[str(sid)] for sid, tic in TIC.items()},
        calibration=read(P / "trials.json"),
        stars={},
        rates={},
    )
    controls(result)
    with (HERE / "split.csv").open() as f:
        entries = {r["source_id"]: r for r in csv.DictReader(f)}
    for g in groups:
        ids = rows(g)
        expected = set(subsample(g))
        for sid in ids:
            name = str(sid)
            path = frozen(sid, g)
            if partial and not path.exists():
                continue
            d = read(path)
            r = dict(group=g, orbit=roster[name], D=d)
            if d["fit"] and d["fit"]["snr"] >= 4:
                path = P / f"{g}_V" / f"{sid}.json"
                if partial and not path.exists():
                    continue
                r["V"] = read(path)
                if r["V"]["joint"]["passed"]:
                    if partial and not (P / "audits" / f"{sid}.json").exists():
                        continue
                    r["audit"] = profile(sid)
            if sid in expected:
                path = P / f"recovery_{g}" / f"{sid}.json"
                if path.exists() or not partial:
                    r["simulation"] = read(path)
            try:
                checkstar(r, entries[name])
            except AssertionError:
                print("Check failed for", sid)
                raise
            result["stars"][name] = r
    if partial:
        print("Intermediate checks passed for", len(result["stars"]), "rows")
        return result
    result["rates"] = sensitivity_tables(result["stars"], groups)
    from vet import eclipse_test

    for sid in ("2248869688214678272", "41439601115709056", "2242646452402754688"):
        if sid not in result["stars"]:
            continue
        r = result["stars"][sid]
        r["inspection"] = eclipse_test(r["orbit"], r["D"], r["V"])
    if extension:
        result["secondary"] = extension_record()
    if FILE.exists():
        old = json.loads(gzip.decompress(FILE.read_bytes()))
        if "secondary" in old:
            if extension:
                for sid, r in old["secondary"]["stars"].items():
                    for key in ("D", "V"):
                        assert r.get(key, {}).get("inputs") == result["secondary"]["stars"][
                            sid
                        ].get(key, {}).get("inputs"), ("secondary", sid)
            else:
                result["secondary"] = old["secondary"]
        assert set(old["stars"]) == set(result["stars"])
        for sid, star in result["stars"].items():
            original = old["stars"][sid]
            for part in ("D", "V", "simulation"):
                assert (part in star) == (part in original), (sid, part, "changed selection")
                if part in star:
                    assert star[part]["inputs"] == original[part]["inputs"], (
                        sid,
                        part,
                        "archive product changed",
                    )
            if "V" in star:
                assert star["V"]["joint"]["passed"] == original["V"]["joint"]["passed"], sid
            if "inspection" in star:
                assert [x["sap_sha"] for x in star["inspection"]["public"]] == [
                    x["sap_sha"] for x in original["inspection"]["public"]
                ]
        for tic, c in b.items():
            for key in ("D_inputs", "V_inputs"):
                assert c[key] == old["benchmarks"][tic][key]
        assert [c["inputs"] for c in result["calibration"]] == [
            c["inputs"] for c in old["calibration"]
        ]
        assert result["rates"] == old["rates"], "recovery accounting changed"
    data = json.dumps(result, separators=(",", ":"), allow_nan=False).encode()
    FILE.write_bytes(gzip.compress(data, compresslevel=7, mtime=0))
    return result


def extension_record():
    from calibrate import SECONDARY, plan
    from hunt import frozen, rows
    from orbits import P

    roster = plan("fast")
    stars = {}
    for g in SECONDARY:
        for sid in rows(g):
            name = str(sid)
            d = json.loads(frozen(sid, g).read_text())
            rec = dict(group=g, orbit=roster[name], D=d)
            if d["fit"] and d["fit"]["snr"] >= 4:
                v = json.loads((P / f"{g}_V" / f"{sid}.json").read_text())
                rec["V"] = v
                if v["joint"]["passed"]:
                    rec["audit"] = json.loads((P / "audits" / f"{sid}.json").read_text())
            stars[name] = rec
    return dict(manifest=(P / "secondary_split.csv").read_text(), stars=stars)


def check_extension(record, primary):
    import io

    text = record["manifest"]
    assert "Secondary manifest SHA-256 " + sha(text.encode()) in (HERE / "JOURNAL.md").read_text(
        encoding="utf8"
    )
    entries = list(csv.DictReader(io.StringIO(text)))
    rows = {r["source_id"]: r for r in entries}
    assert len(rows) == len(entries) == 6304 and not set(rows) & set(primary)
    stars = record["stars"]
    assert set(stars) == {sid for sid, row in rows.items() if row["status"] == "split"}
    for sid, r in stars.items():
        checkstar(r, rows[sid])
    print(
        "Verified secondary",
        len(entries),
        "systems,",
        len(stars),
        "assignments,",
        sum(r.get("V", {}).get("joint", {}).get("passed", False) for r in stars.values()),
        "repeats",
    )


def verify():
    z = json.loads(gzip.decompress(FILE.read_bytes()))
    assert sha(raw_manifest()) == FROZEN == z["split_sha"]
    with (HERE / "split.csv").open() as f:
        entries = list(csv.DictReader(f))
    assert len(entries) == len({e["source_id"] for e in entries}) == 14935
    split = {
        r["source_id"]: r for r in entries if r["status"] == "split" and r["group"] != "benchmark"
    }
    if "secondary" in z:
        check_extension(z["secondary"], [r["source_id"] for r in entries])
        all_stars = {**z["stars"], **z["secondary"]["stars"]}
        audits = [r["audit"] for r in all_stars.values() if "audit" in r]
        winners = Counter(a["models"][0]["name"] for a in audits)
        assert len(all_stars) == 12486 and len(audits) == 200
        assert winners == Counter(dip=186, pulse=5, flare=5, smooth=4)
        assert sum(a["symmetry"]["balanced"] for a in audits) == 28
        exceptions = [a for a in audits if not a["physical"]["overbright"]]
        assert [a["tic"] for a in exceptions] == [70301206]
        assert (
            exceptions[0]["models"][0]["name"] == "dip"
            and not exceptions[0]["symmetry"]["balanced"]
        )
        print(
            "Both searches:",
            len(audits),
            "repeats,",
            dict(winners),
            "and one brightness exception (TIC 70301206).",
        )
    stars = z["stars"]
    assert set(stars) == set(split)
    assert sum("simulation" in r for r in stars.values()) == 768
    controls(z)
    physical_reach(stars)
    for sid, r in stars.items():
        checkstar(r, split[sid])
    for name, m in sensitivity_tables(stars).items():
        assert m == z["rates"][name]
        print(name, m["count"], {h: round(b["eff"], 2) for h, b in m["sensitivity"].items()})
    print(
        "Verified",
        len(entries) - 2,
        "primary systems,",
        len(stars),
        "assignments, both controls, all scored events and injection accounting.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run verification without -O")
    if "--assemble" in sys.argv:
        collect(extension="--secondary" in sys.argv)
    verify()
