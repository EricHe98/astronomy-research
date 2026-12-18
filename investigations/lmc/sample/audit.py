"""Recompute the calibration decisions from published ledgers, without image access.

Run with plain Python, with assertions enabled. Does not import the measurement code.
"""
import csv
from collections import Counter
import hashlib
import itertools
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATES = ("early", "late")


def rows(name):
    with (HERE / (name + ".csv")).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def read(name):
    return json.loads((HERE / (name + ".json")).read_text(encoding="utf-8"))


def p95(seq):
    values = sorted(map(float, seq))
    if not values:
        return None
    z = .95 * (len(values) - 1)
    lo = int(z)
    return values[lo] + (z - lo) * (values[math.ceil(z)] - values[lo])


def close(a, b, tol=1.e-6):
    if a is None or b is None:
        assert a == b, (a, b)
    else:
        assert abs(float(a) - float(b)) < tol, (a, b)


def sky(row):
    h, m, s = map(float, row["ra_hms"].split(":"))
    d, u, v = map(float, row["dec_dms"].split(":"))
    return 15*(h + m/60 + s/3600), d + math.copysign(u/60 + v/3600, d)


def separation(a, b):
    x, y, z, w = map(math.radians, [*a, *b])
    half = math.sin((y-w)/2)**2 + math.cos(y)*math.cos(w)*math.sin((x-z)/2)**2
    return 7200 * math.degrees(math.asin(math.sqrt(half)))


def inputs():
    sample = rows("sample")
    prospective = {r["ogle"]: r for r in sample if r["role"] == "prospective"}
    assert len(sample) == 27 and len(prospective) == 25
    assert sum(r["detector_early"] != r["detector_late"] for r in prospective.values()) == 6
    for prefix, count in [("near_primary", 2431), ("comparison", 7591)]:
        assert sum(int(r[prefix+"_"+ep]) for r in prospective.values() for ep in DATES) == count
    plan = read("fields")
    fields = {r["key"]: r for r in plan["fields"]}
    assert len(fields) == 15 and plan["side"] == 181
    assert sorted(k for f in fields.values() for k in f["association"]) == sorted(prospective)
    for key, f in fields.items():
        for name in f["association"]:
            assert key == "-".join(prospective[name]["detector_"+ep].zfill(2) for ep in DATES)
        near = min(separation(f["sky"], sky(r)) for r in sample)
        close(near, f["nearest_ogle_arcsec"], .00051)
        assert near > 38 and f["detector_margin_arcsec"] > 18
    assert min(separation(a["sky"], b["sky"]) for a, b in itertools.combinations(fields.values(), 2)) > 38
    ledger = read("control_inputs")
    assert len(ledger) == 480 and len({r["dataset"] for r in ledger}) == 352
    assert len({(r["field"], r["index"]) for r in ledger}) == len(ledger)
    expected = set()
    jobs = []
    for key, f in fields.items():
        for ep, det in zip(DATES, key.split("-")):
            for role, indices in plan["windows"][ep].items():
                assert len(indices) == (6 if role == "test" else 10)
                for j in indices:
                    r, = [v for v in ledger if (v["field"], v["index"]) == (key, j)]
                    assert r["sky"] == f["sky"] and r["epoch"] == ep and r["role"] == role
                    assert r["dataset"].endswith("_wfi"+det+"_f146")
                    hashes = r["sha256"]
                    assert set(hashes) == {"data", "dq", "err"}
                    assert all(len(bytes.fromhex(h)) == 32 for h in [r["header_sha256"], *hashes.values()])
                    jobs.append({k:r[k] for k in ("field","epoch","role","index","dataset")})
                    expected.add((key, ep, role, j))
    assert plan["jobs_digest"] == hashlib.sha256(json.dumps(jobs, sort_keys=True).encode()).hexdigest()
    return fields, expected


def positions(fields, expected, summary, windows):
    frames = rows("control_registration")
    assert len(frames) == len(expected)
    assert {(r["field"], r["date"], r["role"], int(r["index"])) for r in frames} == expected
    assert sum(int(r["stars"]) > 0 for r in frames) == summary["registered"]
    for r in frames:
        radii = json.loads(r["reference_radii"])
        assert len(radii) == int(r["stars"]) and (not radii or len(radii) >= 6)
        close(p95(radii), r["p95"] or None)
    good = {(r["field"],r["centre"],r["date"]):r for r in windows if r["status"] == "ok"}
    pairs = rows("control_pairs")
    both = {(k, c) for k,c,_ in good if all((k,c,d) in good for d in DATES)}
    assert len(pairs) == len(both) == summary["comparable"]
    assert {(r["field"], r["centre"]) for r in pairs} == both
    for row in pairs:
        a, b = [good[row["field"], row["centre"], d] for d in DATES]
        for mode in ("bright", "loss", "gain"):
            distance = math.dist(*[[float(r[mode+"_"+s]) for s in "en"] for r in (a,b)])
            close(distance, row[mode+"_shift"])
            if mode == "bright":
                assert int(row["switch"]) == (distance >= .175)
            else:
                repeat = all(int(r[mode+"_displaced"]) for r in (a,b)) and distance <= .1
                assert int(row[mode+"_repeat"]) == repeat
    for flag in ("loss_repeat", "gain_repeat", "switch"):
        assert sum(int(r[flag]) for r in pairs) == summary["switches" if flag=="switch" else flag]
    assert {s["field"] for s in summary["astrometry"]} == set(fields)
    for s in summary["astrometry"]:
        key = s["field"]
        sub = [r for r in pairs if r["field"] == key]
        stable = [r["bright_shift"] for r in sub if r["switch"] == "0"]
        assert (len(stable), len(sub)-len(stable)) == (s["nmatched"], s["nswitch"])
        close(p95(stable), s["matched_p95"])
        close(p95(r["bright_shift"] for r in sub), s["all_p95"])
        for d in DATES:
            z = [v for r in frames if (r["field"],r["date"]) == (key,d) for v in json.loads(r["reference_radii"])]
            close(p95(z), s[d+"_p95"])
        t = [s[k+"_p95"] for k in (*DATES, "matched")]
        floor = None if None in t else max([.05]+t)
        close(floor, s["floor"])
        assert s["pass"] == (len(stable)>=5 and floor is not None and floor<.1)


def decisions(fields, summary, windows):
    centres = set()
    for f in read("control_gaia")["fields"]:
        xy = [(i,x,y) for i,x,y,*_ in f["stars"] if max(abs(x),abs(y))<=5.25]
        centres.update((f["field"],i) for i,x,y in xy)
        for j,pt in enumerate(itertools.product([-4.05,-1.35,1.35,4.05],repeat=2)):
            if all(math.dist(pt,(x,y))>.30 for i,x,y in xy):
                centres.add((f["field"],f"grid{j:02d}"))
    assert len(windows) == 2*len(centres)
    for ep in DATES:
        w = [r for r in windows if r["date"]==ep]
        assert {(r["field"],r["centre"]) for r in w} == centres
        assert Counter(r["status"] for r in w) == summary["counts"][ep]
    groups = {}
    for r in windows:
        if r["status"] != "ok":
            assert not r["absolute"]
            continue
        assert r["detector"] == r["field"].split("-")[DATES.index(r["date"])]
        flux = float(r["peak"])
        assert 8 <= flux < 150 and float(r["coverage"]) >= .85
        band = "faint" if flux<20 else "middle" if flux<50 else "bright"
        assert r["band"] == band
        key = band + ("_pair" if int(r["neighbor_count"]) else "_single")
        groups.setdefault((key, r["date"]), []).append(r)
        close(max(abs(float(r[t])) for t in ("loss","gain")),r["absolute"],1.e-12)
        for t in ("loss","gain"):
            delta = r[t+"_from_alternative"]
            flag = float(r[t+"_offset"])>=.35 and bool(delta) and float(delta)<=.10
            assert flag == bool(int(r[t+"_displaced"]))
    assert len(summary["bins"]) == 6
    for key, info in summary["bins"].items():
        for date in DATES:
            data = groups.get((key,date), [])
            result = info[date]
            det = {r["detector"] for r in data}
            assert {v["omit"] for v in result["tests"]} == det | {None}
            assert len(data) == result["n"] and len(det) == result["detectors"]
            assert len({r["field"] for r in data}) == result["fields"]
            for k in ("loss", "gain", "absolute"):
                close(p95(r[k] for r in data), result[k[:4]+"_p95" if k!="absolute" else "abs_p95"])
            passes = []
            for v in result["tests"]:
                kept = [r for r in data if r["detector"]!=v["omit"]]
                nsky = len({r["field"] for r in kept})
                assert (len(kept),nsky)==(v["n"],v["fields"])
                q = p95(r["absolute"] for r in kept)
                close(q,v["p95"])
                ok = len(kept)>=20 and nsky>=5
                low = q is not None and q<.05
                assert ok == v["enough"] and low == v["below"]
                passes.append(ok and low)
            assert all(passes) == result["passed"]
        assert info["pass"] == all(info[d]["passed"] for d in DATES)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this audit")
    fields, expected = inputs()
    windows, summary = rows("control_windows"), read("control_decision")
    positions(fields, expected, summary, windows)
    decisions(fields, summary, windows)
    print(f"{len(fields)} fields, {len(expected)} cutouts, {len(windows)} windows verified")
    print("Passing strata", [k for k,s in summary["bins"].items() if s["pass"]])
