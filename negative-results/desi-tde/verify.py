"""Offline consistency check over the committed tables.

The default runs in a fresh clone with no archive cache and no third-party packages,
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


def rebuild(output):
    """Reduce archive inputs into a comparison file. Never replace committed data."""
    from pathlib import Path
    from tempfile import TemporaryDirectory

    import numpy as np

    import difference
    import earlier
    import independent
    import repeats
    import supernova

    c=supernova.C
    assert Path(output).resolve()!=Path(HERE,"review.npz").resolve()
    with TemporaryDirectory() as tmp:
        spectral=Path(tmp)/"score.npz"
        supernova.pack(spectral)
        grid=Path(tmp)/"models.npz"
        independent.prepare(grid,c/"templates")
        with np.load(grid) as a,np.load(spectral) as b:
            p={**a,**b}
    for i in (1,2,3,8,9,11,18):
        p[f"r{i}"]=independent.reduce_spec(supernova.rawspec(i))
    p.update(repeats.export())
    p.update(earlier.profiles())
    p.update(difference.export())
    # These are manually cited catalogue entries, like the original ledger.
    # A fresh check of them uses the source IDs and links in REPRODUCE.
    with np.load(os.path.join(HERE,"review.npz")) as src:
        p["citations"]=src["citations"]
    np.savez_compressed(output,**p)


def compare(path):
    """Compare the archive reduction numerically, not by ZIP metadata."""
    import numpy as np

    with np.load(os.path.join(HERE, "review.npz")) as ref, np.load(path) as fresh:
        assert set(ref) == set(fresh)
        for k in ref:
            if ref[k].dtype.kind in "if":
                np.testing.assert_allclose(
                    ref[k],
                    fresh[k],
                    equal_nan=True,
                    rtol=2.0e-5,
                    atol=1.0e-6,
                    err_msg=k,
                )
            elif k in ("matches", "images", "field", "epoch", "cohort", "objects"):
                from io import StringIO

                import pandas as pd

                a, b = [pd.read_csv(StringIO(str(z[k]))) for z in (ref, fresh)]
                pd.testing.assert_frame_equal(
                    a, b, check_exact=False, rtol=2.0e-5, atol=1.0e-6
                )
            else:
                np.testing.assert_array_equal(ref[k], fresh[k])


def details(path, full=False, figure=None, report=None):
    import numpy as np
    from astropy.cosmology import FlatLambdaCDM

    import difference
    import earlier
    import independent as alt
    import repeats
    import supernova

    with np.load(path, allow_pickle=False) as packet:
        ids, table, v, ys, pieces = supernova.audit(packet, full)
        g, reps = repeats.check(packet)
        a, b, positions, rejected = difference.replay(packet)
        time = earlier.wings(packet)
        flux = packet["wings"]
        spec = {i: alt.unpack(packet[f"r{i}"]) for i in [1, 2, 3, 8, 9, 11, 18]}
        refs = json.loads(str(packet["citations"]))
        assert np.all(g.good >= 0) and g.nights.sum() == len(packet["hmjd"]) == 51572
    np.testing.assert_equal(v[(v.index < 10000) & v.passes].index.tolist(), [1, 2])
    cross = ids.set_index("rank").join(v)
    match = cross[(cross.index > 10000) & cross.passes]
    assert len(match) == 19 and (match.z - match.tns).abs().max() < 0.012
    assert v.loc[2, "nIa"] == 5 and v.loc[2, "n_up"] == 5
    np.testing.assert_allclose(
        v.loc[2, ["blue", "red", "gain"]].to_numpy(float),
        [0.854, 0.896, 0.594],
        atol=0.001,
    )
    key = table[table["rank"] == 2]
    assert key.iloc[0]["name"] == "sn2008C"
    np.testing.assert_allclose(key.gain.iloc[0], 0.705, atol=0.002)
    assert key.iloc[5].gain < 0 and key.iloc[-1].joint < 0.45
    print(
        "Ia transfer among named comparison objects",
        len(match),
        "/ 59. Largest |z − z(TNS)|",
        round((match.z - match.tns).abs().max(), 4),
    )
    print("Rank 2, best five blue matches, alternative, joint and fixed-z fits")
    print(key.iloc[:, :8].round(4).to_string(index=False))

    # Green repeat test. Preserve the four rows without a DR24 object and the
    # other missing windows as missing, never negative.
    green = reps[reps.band == "zg"].set_index("rank")
    assert set(supernova.D.index) - set(green.index) == {24, 35, 38, 39}
    for col, den, num in [("delta", 119, 50), ("pre", 118, 62), ("five", 117, 39)]:
        assert (green[col].count(), green[col].ge(0.4).sum()) == (den, num)
        print("Repeat triggers", col, num, "/", den)
    assert g[g.band == "zg"].groupby("rank").delta.max().ge(0.4).sum() == 55
    selected = [276, 283, 378, 575, 671, 739, 869, 916, 968]
    assert set(green.loc[selected].query("delta>=0.4").index) == {276, 575, 671, 916}
    assert green.loc[2, "delta"] > 0.4 > green.loc[2, "five"]
    past = time[(time.lag < -365) & time.release.str.contains("DR17")]
    assert len(past) == 19 and past["rank"].nunique() == 17
    assert set(selected) & set(past["rank"]) == {276, 283, 378}
    q = time[time["rank"] == 283].sort_values("lag")
    np.testing.assert_allclose(q["mean"], [0.144, 0.198, 0.168], atol=0.001)
    print("Past and current H-alpha wings at 283")
    print(
        q[["date", "release", "blue", "red", "mean", "mean_far"]]
        .round(3)
        .to_string(index=False)
    )
    print("Position vs fiber in arcsec, 800 means the earlier rank 8 window")
    print(positions.round(3).to_string())
    assert (
        len(a) == 358
        and len(rejected) == 6
        and (rejected.reason == "archive").sum() == 3
    )
    assert b.groupby("pid").size().eq(131).all()
    assert (
        positions.loc[2, "days"] == 6 and np.hypot(*positions.loc[2, ["E", "N"]]) < 0.10
    )
    assert a[a.repeat].sn.max() < 2.1 and a[a.repeat].shape[0] == 23

    # Different bases and pipeline, same photons. Re-evaluate the foreground
    # model on the known stripped supernova as a guard against overfitting.
    c = {}
    for i, t in spec.items():
        c[i] = alt.classify(
            *t,
            path=path,
            host={8: 0.0391, 18: 0.0346}.get(i),
            emission=i in (2, 8, 18),
            min_age=67.16 if i == 8 else 0,
            z_fixed=supernova.D.loc[i, "z_desi"],
        )
        print(i, {k: str(np.round(v, 4).tolist()) for k, v in c[i].items()})
    np.testing.assert_allclose(c[2]["hsiao"], [0.68, 0.13883, 9], atol=0.001)
    assert c[2]["catalog_all"] < 0.05 and c[2]["blue_to_Si"][0] > 0.76
    assert c[1]["hsiao"][0] > 0.58 and c[3]["hsiao"][0] < 0.12
    assert c[8]["sn1bc"][2] >= 67.16 and c[8]["sn1bc"][0] > 0.67
    z = {}
    for i, guess in ((2, 0.13883), (8, 0.0391), (18, 0.0346)):
        z[i] = alt.line_centers(spec[i], guess)
        print(i, "rest wavelength, narrow z, gain, width", z[i].round(5))
    assert np.max(z[2][:, 2]) < 4
    assert np.min(z[8][:, 2]) > 100 and np.all(abs(z[8][:, 1] - 0.03915) < 0.00025)
    late = alt.late_checks(spec[8], spec[18])
    print("Late spectra", late)
    np.testing.assert_allclose(
        [late["r7400"], late["r7100"], late["r6200"]], [0.868, 0.857, 0.675], atol=0.002
    )
    assert late["8"]["high_z_no_Ha"][0] < 0.23
    for i, host in ((8, 0.0391), (18, 0.0346)):
        cv = alt.foreground(spec[i], host)
        ratio = alt.paschen(spec[i])
        print(
            i,
            "foreground",
            cv,
            "P9,8 / P10",
            np.round(ratio[:, 5:7] / ratio[:, 4, None], 3),
        )
        assert cv["free"][0] > 0.73 and cv["ordered"][0] < 0.64
    assert refs["GSA_8"]["TNS"] == "AT2021agxx"
    assert (
        supernova.D.loc[8].min_mjd - (refs["GSA_8"]["JD_TCB_G"][0][0] - 2400000.5)
        > 69.7
    )

    # One shared anchor uncertainty on all 27 other points.
    q = a.loc[(a["rank"] == 2) & ~a.repeat].sort_values("lag").copy()
    model, scale, low, high = alt.predict(q.lag, q.band, q.flux, q.se, path=path)
    other = (q.lag.abs() > 1.15) | (q.band == "zi")
    residual = (q.flux - model)[other].to_numpy()
    V = np.diag(q.se[other].values ** 2) + np.outer(scale[other], scale[other])
    cost = residual @ np.linalg.solve(V, residual)
    np.testing.assert_allclose(cost, 33.90, atol=0.02)
    assert other.sum() == 27
    scores = alt.pulse_rivals(q, path)
    print(
        "Rank 2 forecast cost", cost, "on", int(other.sum()), "non-anchor observations"
    )
    print(
        "All dates with common normalization refit",
        {s: {k: round(t[0], 2) for k, t in val.items()} for s, val in scores.items()},
    )
    assert all(
        val["Ia"][0] + 5 < min(val["power"][0], val["exponential"][0])
        for val in scores.values()
    )
    a.loc[q.index, "predicted"] = model
    a.loc[q.index, "norm_se"] = scale
    a.loc[q.index, "age_min"] = low
    a.loc[q.index, "age_max"] = high
    print(
        a.loc[q.index, ["lag", "band", "flux", "se", "predicted", "norm_se"]]
        .round(2)
        .to_string(index=False)
    )
    cosmo = FlatLambdaCDM(H0=70.0, Om0=0.3)
    for i, shift, band, lag in [
        (2, alt.ZIA, "zg", -1.0),
        (8, 0.0391, "zr", -46.0),
        (8, 0.372, "zr", -46.0),
    ]:
        point = a[(a["rank"] == i) & (a.band == band) & ((a.lag - lag).abs() < 0.1)]
        f = point.flux.item()
        print(
            i,
            round(cosmo.luminosity_distance(shift).value, 2),
            "Mpc, uncorrected magnitude",
            round(2.5 * np.log10(3631e6 / f) - cosmo.distmod(shift).value, 2),
        )

    if report:
        from pathlib import Path

        directory = Path(report)
        directory.mkdir(parents=True, exist_ok=True)
        for name, data in [
            (
                "all",
                cross.join(
                    green[["delta", "start", "pre", "five", "n", "distant"]]
                ).reset_index(),
            ),
            ("matches", table),
            ("epochs", time),
            ("images", a),
            ("rejected", rejected),
            ("fields", b),
            ("astrometry", positions.reset_index()),
            ("seasons", g),
        ]:
            data.to_csv(directory / (name + ".csv"), index=False)
    if figure:
        from figure import draw

        draw(figure, table, ys, pieces, a, scores, spec, time, flux)
    print(
        "Follow-up replay passed. Archive downloads and full template ranking are separate checks."
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--details", action="store_true", help="Replay the new measurements offline."
    )
    parser.add_argument("--figure", metavar="PNG")
    parser.add_argument("--tables", metavar="DIR", help="Export the audit tables.")
    parser.add_argument(
        "--library",
        action="store_true",
        help="Rerank with the public SNID 2.0 library (download if absent).",
    )
    parser.add_argument(
        "--rebuild",
        metavar="DEST.npz",
        help="Rebuild from archive cache and compare to the committed review.",
    )
    args = parser.parse_args()
    check()
    path = os.path.join(HERE, "review.npz")
    if args.rebuild:
        if not args.rebuild.endswith(".npz"):
            parser.error("Specify a new .npz output.")
        rebuild(args.rebuild)
        compare(args.rebuild)
    if args.details or args.figure or args.tables or args.library or args.rebuild:
        details(path, args.library, args.figure, args.tables)
