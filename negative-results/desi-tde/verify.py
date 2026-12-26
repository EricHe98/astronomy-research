"""Offline consistency check over the committed tables.

This runs in a fresh clone with no archive cache and no third-party packages,
because it only reads the CSV and JSON files beside it. It can't tell whether
the archives would return the same spectra today. What it can do is stop the
report's boundary from drifting away from its own tables again, which is how
a count of 51 green flares, true only inside rank 1,000, ended up describing
a table that holds 58. Identity checks run through targetid, because rank
only describes one ranking and a reordered rerun shouldn't be able to hand
one object's verdict to another while this check still passes.
"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FLARE = 0.4
WINDOWS = [f"{b}_{w}_excess" for b in ("zg", "zr", "zi") for w in ("w7", "w30")]


def table(name):
    with open(os.path.join(HERE, name), newline="") as f:
        return list(csv.DictReader(f))


def num(row, col):
    value = row.get(col, "")
    return float(value) if value not in ("", None, "nan") else None


def count(rows, col, threshold=FLARE):
    usable = [r for r in rows if num(r, col) is not None]
    return sum(num(r, col) >= threshold for r in usable), len(usable)


def check():
    exposures = table("exposures.csv")
    controls = table("exposures-controls.csv")
    ledger = table("dispositions.csv")
    classifications = table("classifications.csv")
    archives = table("archives.csv")
    with open(os.path.join(HERE, "calibration.json")) as f:
        calibration = json.load(f)

    assert len(exposures) == 1049, len(exposures)
    ranks = [int(r["rank"]) for r in exposures]
    assert len(set(ranks)) == len(ranks) and max(ranks) == 1210
    assert count(exposures, "zg_w30_excess") == (58, 864)
    assert count(exposures, "zg_w7_excess") == (62, 675)
    assert count([r for r in exposures if int(r["rank"]) <= 1000],
                 "zg_w30_excess")[0] == 51
    green = [r for r in exposures
             if any((num(r, c) or -99) >= FLARE
                    for c in ("zg_w7_excess", "zg_w30_excess"))]
    assert len(green) == 85
    assert sum(int(r["rank"]) > 40 for r in exposures
               if (num(r, "zg_w30_excess") or -99) >= FLARE) == 53
    flares = {int(r["targetid"]) for r in exposures
              if any((num(r, c) or -99) >= FLARE for c in WINDOWS)}
    assert len(flares) == 93
    exposure_targets = [int(r["targetid"]) for r in exposures]
    assert len(set(exposure_targets)) == len(exposure_targets)

    for kind, expected in (("quiet-control", (0, 41)),
                           ("agn-control", (3, 44))):
        rows = [r for r in controls if r["kind"] == kind]
        assert count(rows, "zg_w30_excess") == expected, kind

    ledger_ranks = [int(r["rank"]) for r in ledger]
    ledger_targets = [int(r["targetid"]) for r in ledger]
    assert len(ledger) == 124 and len(set(ledger_ranks)) == 124
    assert len(set(ledger_targets)) == 124, "the ledger holds a target twice"
    assert set(range(1, 41)) <= set(ledger_ranks)
    assert flares <= set(ledger_targets), "a strong flare has no ledger row"
    # Every ledger row with a light curve has to describe the same target in
    # both tables. Rank 39 is the one top-forty lead with no cached curve.
    exposure_by_target = {int(r["targetid"]): r for r in exposures}
    for r in ledger:
        exposure = exposure_by_target.get(int(r["targetid"]))
        if exposure is None:
            assert int(r["targetid"]) == 39628364855642127
            continue
        assert num(r, "z_desi") == num(exposure, "z")
        assert num(r, "min_mjd") == num(exposure, "min_mjd")
        assert num(r, "zg_w30_excess") == num(exposure, "zg_w30_excess")
    assert all(r["verdict"] and r["reason"] for r in ledger)
    verdicts = {}
    for r in ledger:
        verdicts[r["verdict"]] = verdicts.get(r["verdict"], 0) + 1
    assert verdicts == {"untested": 94, "no_strong_flare": 21,
                        "known_transient": 3, "agn_or_misredshift": 3,
                        "unclassified_flare": 2, "known_tde": 1}, verdicts
    top = [r for r in ledger if int(r["rank"]) <= 40]
    no_usable = sorted(int(r["rank"]) for r in top
                       if not any(r[f"{b}_status"] == "usable"
                                  for b in ("zg", "zr", "zi")))
    assert no_usable == [4, 24, 25, 32, 35, 38, 39], no_usable
    assert all(r["verdict"] == "untested"
               for r in top if int(r["rank"]) in no_usable)
    by_target = {int(r["targetid"]): r for r in ledger}
    rank283 = by_target[39633090301134720]
    assert rank283["verdict"] == "untested"
    assert "ZTF22aaaybir" in rank283["alerts_near_epoch"]
    assert by_target[39627782564610090]["verdict"] == "unclassified_flare"
    assert by_target[39627842551552063]["verdict"] == "unclassified_flare"
    assert by_target[39627899170457132]["agn_maskbits"] == "47109"
    assert "ZTF23abmjbof" in by_target[39627899170457132]["alerts"]

    spans = [num(r, "coadd_span_days") for r in exposures]
    assert max(spans) > 342 and sum(s > 0.5 for s in spans) == 103
    assert all(r[f"{b}_status"] in ("usable", "no_near_observation",
                                    "missing_baseline", "no_clean_source")
               for r in exposures for b in ("zg", "zr", "zi"))

    gate = calibration["is_lead_gate"]
    assert gate["controls"] == {"leads": 8, "total": 2000}
    assert gate["recovery"]["ASASSN-14li|0.35"] == {"leads": 323, "total": 500}
    assert gate["recovery"]["ASASSN-14li|0.5"] == {"leads": 447, "total": 500}
    assert gate["recovery"]["AT2019qiz-early|0.35"] == {"leads": 26, "total": 500}
    assert "pixel stage" in gate["conditional_on"]

    assert len(classifications) == 40
    assert all(int(r["targetid"]) for r in classifications)
    winners = [min(("rms_Ia", "rms_II", "rms_Ib/c", "rms_TDE"),
                   key=lambda c: num(r, c)) for r in classifications]
    assert winners.count("rms_TDE") == 31
    classified = {int(r["targetid"]): r for r in classifications}
    assert len(classified) == 40
    assert set(classified) == {int(r["targetid"]) for r in top}
    assert classified[39627842551552063]["best_Ia"] == "2021pxl"
    archive_targets = [int(r["targetid"]) for r in archives]
    assert len(set(archive_targets)) == len(archive_targets)
    assert set(archive_targets) <= set(ledger_targets), \
        "archives.csv and the ledger disagree about their targets"

    with open(os.path.join(HERE, "figure.png"), "rb") as f:
        assert f.read(8) == b"\x89PNG\r\n\x1a\n"
    print("desi-tde committed tables are consistent: 1,049 exposures, "
          "58/864 green thirty-day flares, 62/675 seven-day, "
          "124 ledger rows with 94 untested")
    return 0


if __name__ == "__main__":
    sys.exit(check())
