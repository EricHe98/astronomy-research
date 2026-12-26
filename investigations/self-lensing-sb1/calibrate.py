"""Calibration first. A discovery solution is immutable after its prospective commit."""

import csv
import hashlib
import json
import sys

from light import fetch
from orbits import HERE, TIC, P
from pulse import Curve, decide, grid, scan

SECONDARY = ("fast", "faint")


def manifest(group):
    return P / "secondary_split.csv" if group in SECONDARY else HERE / "split.csv"


def plan(group=None):
    assert (
        hashlib.sha256((HERE / "split.csv").read_text().encode()).hexdigest()
        == "e1907e7c9d06e953948212e66131c5b8d57e5ed07da1db92ea2ca8bcbccacf7a"
    )
    file = manifest(group)
    if group in SECONDARY:
        checksum = hashlib.sha256(file.read_text().encode()).hexdigest()
        assert "Secondary manifest SHA-256 " + checksum in (HERE / "JOURNAL.md").read_text(
            encoding="utf8"
        ), "Commit the split first"
    roster = json.loads(
        (P / ("plan_secondary.json" if group in SECONDARY else "plan.json")).read_text()
    )
    with file.open() as stream:
        split = {
            r["source_id"]: r["assigned"] for r in csv.DictReader(stream) if r["status"] == "split"
        }
    assert set(split) == set(roster)
    for sid, o in roster.items():
        assert (
            str(o["id"]) == sid and " ".join(f"{w}{s}.{k}" for s, k, w in o["events"]) == split[sid]
        )
    return roster


def load(o, part, tic):
    result = {}
    for sec in sorted({s for s, k, a in o["events"] if a == part}):
        t, y, dt, meta = fetch(tic, sec)
        if len(t) > 10:
            result[sec] = Curve(t, y, dt, meta)
    return result


def bench(part):
    roster = plan()
    path = HERE / "forecast.json"
    d = {} if part == "D" else json.loads(path.read_text())
    for sid, tic in TIC.items():
        o = roster[str(sid)]
        data = load(o, part, tic)
        fixed = None if part == "D" else d[str(tic)]["D"]
        b = scan(o, data, part, fixed)
        assert b is not None
        rec = d.setdefault(str(tic), {})
        rec[part] = b
        rec[part + "_inputs"] = [v.meta for v in data.values()]
        rec["source_id"] = sid
        rec["tc"] = o["tc"]
        rec["period"] = o["period"]
        rec["cov"] = o["cov"]
        rec["trials"] = len(grid(o))
        if part == "V":
            rec["joint"] = decide(fixed, b)
        print(
            tic,
            part,
            {k: round(float(v), 6) for k, v in b.items() if k != "events"},
            len(b["events"]),
            rec.get("joint"),
        )
        print([(p["sector"], round(p["ppt"], 3), round(p["se"], 3)) for p in b["events"]])
    target = path if part == "D" else P / "benchmark.json"
    text = json.dumps(d, indent=2, allow_nan=False, default=lambda z: z.item()) + "\n"
    if target.exists():
        assert target.read_text() == text
    else:
        target.write_text(text, encoding="utf8", newline="\n")


if __name__ == "__main__":
    bench(sys.argv[1])
