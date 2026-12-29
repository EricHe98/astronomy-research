"""Run the two-star census with no archive access. Use --ledger for the selection table."""

import argparse, sys
import numpy as np
import pandas as pd
from archive import FRAME, DEAD, ROOT, unpack
from obtain import DEVEL, Z
from measure import locate, eventstat, zero, reduce, period
from census import info, scores
from pixels import centers, EXTRA
from ground import rband
from profile_check import inspect, stress, area_check
from calibrate import benchmark, ztrial

SHORT = [6, 30, 33, 39, 63]


def census(d):
    out = []
    for s in FRAME:
        if s in DEAD:
            out.append(
                dict(
                    star="Z" if s in Z else "EX",
                    sector=s,
                    sample="extra",
                    reason="detector margin",
                )
            )
            continue
        t, y = unpack(d, s)
        assert np.all(np.diff(t) > 0) and np.isfinite(y).all()
        alt = {
            k: d[k + str(s)]
            for k in ("pdc", "fast", "pixel", "wide", "small")
            if k + str(s) in d
        }
        x, rows = info(s, t, y, alt)
        if not rows:
            rows = [
                dict(
                    star="Z" if s in Z else "EX",
                    sector=s,
                    sample=(
                        "extra"
                        if s in EXTRA
                        else "development" if s in DEVEL else "later"
                    ),
                    reason="no qualifying peak",
                )
            ]
        for r in rows:
            r["n_orbit"] = len(x)
            r["cadences"] = len(t)
            if "reason" not in r:
                r["reason"] = "matched" if np.isfinite(r["H"]) else "<3 shared levels"
        out.extend(rows)
    return (
        pd.DataFrame(out).sort_values(["star", "sector", "peak"]).reset_index(drop=True)
    )


def report(d, df):
    assert len(df) == 65 and df.peak.count() == 43 and df.H.count() == 33
    assert df.groupby("sector").first().n_orbit.sum() == 10126
    src = pd.read_csv(ROOT / "sources.csv")
    lc = src[src.file.str.endswith("s_lc.fits")]
    assert len(lc) == 52 and lc.used.sum() == 825643 and lc.total.sum() == 1005522
    print(df.groupby(["star", "sample", "reason"]).size())
    scores(df)
    ex = df[(df.star == "EX") & (df["sample"] != "control") & df.H.notna()]
    later = ex[ex["sample"] == "later"].groupby("sector").median(numeric_only=True)
    block = ex.groupby("sector").median(numeric_only=True)
    assert (
        len(later) == 9
        and sum(later.H > 0) == 8
        and sum(block.H > 0) == 18
        and len(block) == 22
    )
    assert len(ex) == 24 and (np.diff(ex.peak) > 4).all()
    bounds = [(s, *unpack(d, s)[0][[0, -1]]) for s in FRAME if s not in Z + EXTRA]
    ep = pd.DataFrame(bounds, columns=["s", "start", "end"]).set_index("s")
    season = ((ep.start - ep.end.shift()) > 120).cumsum().reindex(block.index)
    print(
        "EX block medians",
        block.groupby(season).H.median().round(5).tolist(),
        "deletions",
        [
            round(float(block.H[season != i].median()), 5)
            for i in sorted(season.unique())
        ],
    )
    print(
        "EX widths",
        block.width_s.describe().round(3).to_dict(),
        "two negative wings",
        ((block.ingress < 0) & (block.egress < 0)).sum(),
    )
    strict = ex[ex.complete == True]
    print("Strict EX", strict.sector.tolist(), strict.H.round(4).tolist())
    assert len(strict) == 9 and all(strict.H > 0)
    z = df[(df.star == "Z") & df.H.notna()]
    print(
        z[
            [
                "sector",
                "days",
                "H",
                "width_s",
                "area_s",
                "scaled_s",
                "small",
                "wide",
                "pixel",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )
    ix = z[(z.complete == True) & (z.days < 4)]
    assert ix.sector.tolist() == SHORT and all(ix.H < 0) and all(ix.ingress > 0)
    np.testing.assert_allclose(
        ix.width_s, [152.74, 163.32, 144.11, 140.84, 97.52], atol=0.02
    )
    assert np.allclose(ix.H, [-0.1037, -0.1345, -0.0844, -0.0878, -0.0732], atol=0.0001)
    spreads = []
    for s in [*SHORT, 65, 93]:
        t, y = unpack(d, s)
        a, fixed, stats, v = inspect(t, y, s)
        w = stress(t, y, s)
        c = centers(d[f"centroid{s}"])
        print(
            s,
            "integral ratio, RMS scale/shift/broaden/fixed, fit, wings",
            stats.round(5),
            "width range",
            np.round([min(w), max(w)], 1),
            "centroid separation",
            round(np.linalg.norm(c[0] - c[1]), 4),
        )
        if s in SHORT:
            spreads.append(stats[7])
            ar = area_check(t, y, s)
            assert ar.min() > 0.93 and ar.max() < 1.11
            print("ratio range", np.round([ar.min(), ar.max()], 4))
            assert stats[2] > 2.5 * stats[3] and min(stats[-3:-1]) > 1
            assert abs(stats[0] - 1) < 0.04
            if s != 63:
                assert stats[-1] > 0
            assert (
                min(w) > 75
                and min(v) > 0
                and 0.96 < stats[0] < 1.02
                and stats[4] < stats[2]
            )
        assert np.linalg.norm(c[0] - c[1]) < 0.02
    for s in [15, 93]:
        for m in [32768, 4096, 36864]:
            a = d[f"flag{m}_{s}"]
            print(
                "flag stress",
                s,
                m,
                [eventstat(a, e).round(4).tolist() for e in locate(a)],
            )
    t, y = unpack(d, "ffi93")
    p = period(93)
    x = reduce(t, y, p, zero(t, y, p))
    print(
        "S93 refound levels in FFI",
        eventstat(x, locate(x)[0]).round(4),
        inspect(t, y, 93)[2].round(4),
    )
    a, m, c = rband(d["ground"])
    print(
        "R band mJy, matched decline and contrasts", a.round(3), m.round(3), c.round(5)
    )
    np.testing.assert_allclose(c[:, 1], [0.0028, -0.0024], atol=0.0001)
    for outer in [0.11, 0.12, 0.13]:
        for core in [0.012, 0.020, 0.030]:
            c = rband(d["ground"], outer, core)[2]
            assert np.all(c[:, 3] > 0) and np.abs(c[:, 1]).max() < 0.014
    a = benchmark(lambda s: unpack(d, s))
    assert np.isfinite(a[:, 3]).sum() == 276
    b = ztrial(lambda s: unpack(d, s))
    assert len(b) == 960 and not np.any((b[:, 2] <= -0.07) & (b[:, 3] >= 90))
    scale = 2 * np.pi * 0.734 * 695700
    print(
        "Z orbital speed and extra projected rms, km/s and km",
        scale / (period(6) * 86400),
        scale * np.array([min(spreads), max(spreads)]),
    )
    print("DR3 distance scales in pc", 1000 / np.array([4.14669698, 8.28048179]))


def main():
    import hashlib

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ledger", action="store_true")
    args = parser.parse_args()
    path = ROOT / "cadences.npz"
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "3b18b69d417a297bc6cf6b6c0c514e0a5beff54fcba980a2c393a1616aef6fc8"
    )
    # Text-mode line endings may differ across systems.
    assert (
        hashlib.sha256(
            (ROOT / "sources.csv").read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest()
        == "6d54f9af9b9b09fd6cab46d4edc51925bfbdccdfd406f6e61779b10d5d861d54"
    )
    with np.load(path) as d:
        df = census(d)
        assert len(set(df.sector)) == 61
        if args.ledger:
            df.to_csv(sys.stdout, index=False, float_format="%.8g", lineterminator="\n")
            return
        report(d, df)
        print(
            "PASS: 52 target sectors and 9 additional footprints, including 5 detector margins."
        )


if __name__ == "__main__":
    main()
