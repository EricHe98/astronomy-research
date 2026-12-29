"""Cache-free replay from the committed ledger. --full regenerates every injection."""

import os

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import sys, hashlib
from pathlib import Path
import pandas as pd
import numpy as np
from astropy.utils import iers
from benchmark import blind, cyc
from campaign import sector
from early import early, seasons
from geometry import EPOCH, GAP, P, orbit, prediction, score
from independent import infrared_test, ir_null
from localization import locate
from alternatives import distort, widths, resample, mechanics
from trials import translate

iers.conf.auto_download = False
ROOT = Path(__file__).resolve().parent
FILE = ROOT / "observations.npz"
SHA = "a9d4eba3a77606660951893b7f434a931f835b98bae3f485c74373fd6b6b85c3"
SECTORS = (6, 32, 98, 110)


def table(d, key):
    return pd.DataFrame(
        {k[len(key) + 1 :]: d[k] for k in d.files if k.startswith(key + "_")}
    )


def controls(d):
    for name, period, t0 in [
        ("par", 4.673903, 4849.9008),
        ("jw", 5.299180, -295.54721),
        ("bd", P, EPOCH),
    ]:
        w = table(d, "w" + name)
        samples = {}
        for b, k in w.groupby("band"):
            v = k[(k.err < 0.1) & (k.q > 0) & k.mag.notna()]
            samples[b] = (v.t, 10 ** (-0.4 * (v.mag - v.mag.median())))
        if name != "bd":
            for s in SECTORS[:2]:
                for j, label in enumerate(["joint", "simple"]):
                    samples[f"{s}{label}"] = (
                        d[f"{name}{s}_t"],
                        d[f"{name}{s}_y"][:, j],
                    )
        for key, (t, y) in samples.items():
            _, c, g = blind(t, y, period, False)
            phases = ((np.array([c, c + g]) - t0) / period) % 1
            print(name, key, len(t), phases.round(4))
            if "joint" in key:
                assert (
                    max(abs(cyc(phases, 0.5))) < 0.018 and abs(g / period - 0.5) < 0.02
                )


def legacy(d):
    old = table(d, "old")
    assert len(old) == 3718
    v = blind(old.t, 10 ** (-0.4 * old.mag))
    print("historical two-dip recovery", v, v[2] / v[0])
    assert abs(v[0] - 9.779556) < 0.001 and abs(v[2] / v[0] - 0.33193) < 0.02
    gaps = []
    for label, a in [
        ("old", old),
        ("I", old[old.band == "I"]),
        ("JHK", old[old.band != "I"]),
        ("no rotation", old),
        ("single period", old),
    ] + [(int(i), old[seasons(old.t) != i]) for i in np.unique(seasons(old.t))]:
        z = early(a, rot=label != "no rotation", independent=label != "single period")[
            0
        ]
        gaps.append(z[1] - z[0])
        print(label, "gap O-C", round(gaps[-1], 4))
    assert max(abs(np.array(gaps) - gaps[0])) < 0.1
    return [0, gaps[0], 0.1]


def auxiliary(d):
    for name in ("gaia", "ztf"):
        tab = table(d, name)
        t = tab.g_t if name == "gaia" else tab.t
        m = tab.g_mag if name == "gaia" else tab.mag
        h = cyc(t - EPOCH, P) * 24
        print(
            name,
            len(t),
            sum(abs(h) < 6),
            sum(abs(h - GAP * 24) < 6),
            "median",
            np.nanmedian(m),
        )
        if name == "gaia":
            print(
                "Gaia G minimum",
                m.max(),
                h.iloc[np.nanargmax(m)],
                "RP",
                tab.rp_mag.iloc[np.nanargmax(m)],
                "CCDs",
                tab.g_n_obs.sum(),
            )
        else:
            print(
                "unflagged",
                sum(tab.catflags == 0),
                "typical error",
                tab.magerr.median(),
            )
    iw = table(d, "ir")
    print(
        "NEOWISE input and used",
        len(iw),
        sum((iw.qual_frame > 0) & np.isfinite(d["forced"][:, 0, 0])),
    )
    for band in [1, 2]:
        a = iw[
            (iw.qual_frame > 0) & np.isfinite(d["forced"][:, 0, 0]) & (iw.band == band)
        ]
        delta = np.min(
            abs(a.mjd_obs.to_numpy()[:, None] - table(d, "wbd").raw.to_numpy()), axis=1
        )
        print(
            "W",
            band,
            "usable, missing catalog, missing within five hours",
            len(a),
            sum(delta > 0.00005),
            sum((delta > 0.00005) & (a.h.abs().to_numpy() < 5)),
        )
    best, ref, _, jack = infrared_test(iw, d["forced"])
    np.testing.assert_allclose(
        [best[0], ref[7] - best[7], jack], [2.557, 20.135, 0.439], atol=0.01
    )
    swaps = d["signs"]
    print(
        "WISE static, visits flipped",
        int(sum(swaps[:, 1] >= swaps[0, 1] - 1e-4)),
        len(swaps),
        "RMS",
        np.mean(swaps[:, 0] ** 2) ** 0.5,
    )
    if "--full" in sys.argv:
        np.testing.assert_allclose(swaps, ir_null(iw, d["forced"]), atol=0.006)
    return best


def check():
    assert hashlib.sha256(FILE.read_bytes()).hexdigest() == SHA
    data = np.load(FILE, allow_pickle=False)
    gaps = [legacy(data)]
    controls(data)
    auxiliary(data)
    cal = []
    counts = []
    skews = []
    for s in SECTORS:
        v = table_data(data, s)
        saved = [v[k] for k in ["static", "moving"]]
        if "--full" in sys.argv:
            for a, delta in zip(saved, [0, 2.6]):
                np.testing.assert_allclose(
                    a, translate(v["t"], v["y"], s, delta), atol=0.0001
                )
        ev, b = sector(s, v["t"], v["y"], saved)
        events = ev[ev.phot == 0]
        print(
            "sector",
            s,
            "excluded",
            list(ev[ev.phot < 0][["n", "j"]].itertuples(index=False, name=None)),
        )
        both = events.pivot(index="n", columns="j", values="oc").dropna()
        print("same cycle gap residuals", (both[1] - both[0]).round(4).to_list())
        print(
            events[["n", "j", "c", "oc", "depth", "sn"]].round(3).to_string(index=False)
        )
        print(
            "year/gap/error",
            np.round(b["row"], 5),
            "variant gaps",
            np.round(b["variants"], 3),
        )
        print(
            "simulation RMS",
            b["sim"],
            "recover within hour",
            sum(abs(b["moving"][:, 3]) < 1),
            "of",
            len(saved[0]),
            "signal/max off",
            b["sn"],
            max(saved[0][:, 4]),
        )
        assert b["sn"] > max(saved[0][:, 4])
        for j in (0, 1):
            m = v["image"][events.j.to_numpy() == j].mean(0)
            pos = locate(m, v["psf"], v["nei"], v["pos"], v["xy"])
            print("A" if not j else "B", "pixels to target/nearest", pos[3:5].round(3))
            assert pos[3] < 0.4 and pos[4] > 1.5
        skew = distort(v["t"], v["y"][:, 0], events)
        skews.append(skew)
        print(
            "skew ramps",
            skew.round(3),
            "widths",
            widths(v["t"], v["y"][:, 0], events).round(3),
        )
        gaps.append(b["row"])
        cal.append(b)
        counts.append(len(events))
    assert counts == [4, 5, 7, 6]
    dev = orbit(gaps[:3])
    full = orbit(gaps)
    gain = sum(score(dev, *r) for r in gaps[3:])
    print("forecast parameters", dev, "score", gain, "all", full)
    print("two late gaps", np.array(gaps[3:])[:, 1] + GAP * 24)
    print(
        "expected residuals",
        [(r[0], dev[1] + prediction(r[0], dev[2])) for r in gaps[3:]],
    )
    np.testing.assert_allclose(dev[:3], [0.17938, 0.09966, 0.26654], atol=0.001)
    np.testing.assert_allclose(
        [gain, full[2], full[3] - full[4]], [23.45, 0.26538, 37.52], atol=0.02
    )
    for j in range(5):
        left = orbit(np.delete(gaps, j, axis=0))
        print("drop", j, "rate", left[2])
        assert left[2] > 0
    for col in np.transpose(skews):
        g = np.array(gaps)
        g[1:, 1] = col
        tab = orbit(g)
        print("coherent skew rate and gain", tab[2], tab[3] - tab[4])
    ranks = resample(gaps, cal)
    assert max(ranks) < full[3] - full[4]
    mechanics(gaps)
    print(
        "PASS • 22 TESS eclipse times, two withheld sectors, gain %.2f • %.4f deg/yr conditional"
        % (gain, full[2])
    )


def table_data(d, s):
    key = f"bd{s}_"
    return {k[len(key) :]: d[k] for k in d.files if k.startswith(key)}


def compare(path):
    with np.load(FILE) as a, np.load(path) as b:
        assert set(a.files) == set(b.files)
        for k in a.files:
            assert a[k].shape == b[k].shape, k
            if a[k].dtype.kind in "fc":
                np.testing.assert_allclose(
                    a[k], b[k], rtol=1.0e-9, atol=1.0e-7, equal_nan=True, err_msg=k
                )
            else:
                np.testing.assert_array_equal(a[k], b[k], err_msg=k)
    print("All rebuilt arrays match.")


if __name__ == "__main__":
    if "--compare" in sys.argv:
        compare(sys.argv[sys.argv.index("--compare") + 1])
    check()
