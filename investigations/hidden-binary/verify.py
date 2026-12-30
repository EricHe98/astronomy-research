"""Reproduce the controls, optical forecast, IR test, and physical interpretation."""

import os, sys
import numpy as np
import pandas as pd
from calibrate import algebra, run, unpack, orbit_grid
from spectra import phase
from tracks import fit, profile, signal, shuffle
from assess import (
    season_tests,
    free_epochs,
    sense,
    spot,
    validate,
    leverage,
    exact,
    compare,
    rotation_rival,
    terrestrial,
    offset_test,
)
from physics import drift, physical, companion
from science import VARIANTS
from sensitivity import best
from rivals import opposite
from obtain import HERE, catalog

K = 24.09


def close(a, b, tol=0.006):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def audit(inst):
    ir = inst == "APOGEE"
    print("\n", inst)
    with np.load(inst.lower() + ".npz") as d, np.load(
        inst.lower() + "-rivals.npz"
    ) as aux:
        m, p = unpack(d, "base")
        assert len(m) == (11 if ir else 18) and np.all(np.diff(m[:, 0]) > 0.8)
        print(
            "Band pixels, usable visits",
            d["length"],
            [np.count_nonzero(q[2]) for q in p],
        )
        b = m[:, 0]
        u = signal(b)
        estimates = {}
        for key in VARIANTS:
            _, q = unpack(d, key)
            estimates[key] = fit(q, u)
            print(key, estimates[key].round(5))
        k, g, z, f = estimates["base"]
        close([k, g, z], [18.43, -25.56, 15.67] if ir else [24.09, -27.14, 25.74])
        epochs = season_tests(m, p, K)
        print(
            "Separate epochs, free K/gamma/score/scale, then locked gamma/score/scale and rank",
            epochs,
        )
        if ir:
            close(epochs[:, -2:], [[20, 720], [1, 120]], 0)
        else:
            close(epochs[:, 0], [22.87, 24.98])
        print("Individual bands, free fit, locked rank exceedances")
        arms = []
        for q in p:
            s = shuffle([q], u, K, n=9999)
            a = fit([q], u)
            arms.append(a[0])
            print(a.round(5), s[0], sum(s[1:] >= s[0]))
        close(arms, [23.54, 18.11, 51.00] if ir else [24.08, 24.58, 23.88])
        locked = fit(p, u, speed=np.array([K]), refine=False)
        rev = fit(p, u, speed=np.array([-K]), refine=False)
        print("Fixed/reversed grid", locked, rev)
        close([locked[2], rev[2]], [14.965, 6.573] if ir else [25.439, 7.244])
        assert locked[3] > 0 and locked[2] > max(0.0, rev[2])
        print("Exact optical gamma", profile(p, -27.145 + K * u))
        print("Independent era offsets", compare(m, p, K))
        ranks = validate(m, p, K)
        print("Locked score, exceedances, 99th percentile, max", ranks)
        close(ranks[:, 1], [0, 4] if ir else [0, 0], 0)
        if ir:
            full = exact(p, u, K, b > 2457000)
            print("Within-era count, inclusive rank and maximum rival", full)
            assert full[:2] == (86400, 26)
        lev = leverage(m, p, K)
        jk, err, _, rv = free_epochs(m, p)
        print("Night jackknife error and range", err, jk.min(axis=0), jk.max(axis=0))
        print("Exceedances after dropping each night", lev[:, 1])
        assert np.max(lev[:, 1]) == (1 if ir else 0)
        close(err[0], 4.859 if ir else 0.818)
        free, alias = sense(p, m)
        print(
            "Local free phase and fixed-phase daily, yearly, span aliases", free, alias
        )
        rot = rotation_rival(m, p)
        sky = terrestrial(m, p)
        slow = fit(p, u, speed=np.arange(-2.0, 2.1, 0.25))
        print("5.7 d, terrestrial, slow", rot, sky, slow)
        assert z > max(rot[-1], sky, slow[2], alias[:, 3].max())
        ss = spot(aux)
        print("Surface ratio, cool/hot/spot score and scale, joint scales", ss.round(5))
        if not ir:
            assert np.all(ss[:, 5] < 0)
        a0, a1 = drift(d, aux)
        change = offset_test(m, p, K, a1)
        print("Relative change, error, and deletion envelope", change)
        close([change[0][-1], change[1][-1]], [-3.36, 4.30] if ir else [0.29, 2.64])
        neighborhoods = np.array([fit(p, u, np.abs(b - t) > 5) for t in b])
        out = np.abs((phase(b) + 0.25) % 0.5 - 0.25) > 0.035
        unclipped = fit(p, u, out)
        nearby = [neighborhoods[:, 0].min(), neighborhoods[:, 0].max(), unclipped[0]]
        print("Group deletions and outside-eclipse K", nearby, out.sum())
        close(nearby, [14.22, 21.59, 17.60] if ir else [23.38, 24.97, 24.12])
        vals = [np.nanmedian(t, axis=0) for t in (a0, a1)]
        swings = [
            np.linalg.lstsq(np.c_[u, np.ones(len(u))], a, rcond=None)[0][0]
            for a in vals
        ]
        print("Apparent A amplitudes before and after", swings)
        close(swings, [2.292, 0.691] if ir else [0.863, 0.183])
        table = pd.DataFrame(
            dict(
                instrument=inst,
                bjd_tdb=b,
                phase=phase(b),
                bc_kms=m[:, 1],
                exptime_header_s=m[:, 2],
                usable_bands=np.sum([q[2] > 0 for q in p], axis=0),
                A_raw_kms=vals[0],
                A_sub_kms=vals[1],
                B_conditional_peak_kms=rv,
                B_optical_prediction_kms=-27.145 + K * u,
                omit_K_kms=jk[:, 0],
                omit_exceed_999=lev[:, 1].astype(int),
            )
        )
    return table, k, err[0], g


def main():
    os.chdir(HERE)
    algebra()
    assert catalog().group.value_counts().to_dict() == dict(
        benchmark=33, control=30, field=110, optical=18, reserve=11, template=3
    )
    assert catalog().path.is_unique
    with np.load("controls.npz") as d:
        r = run(d)
        close(orbit_grid(d["bench"], d["ccf"], "4285087")[:, 0], [84, -86], 0)
        close(orbit_grid(d["bench"], d["ccf"], "6131659")[:, 0], [41, -12], 0)
        assert np.all(r[:, 4] >= 10)
        assert np.all((abs(r[:10, 7::4] - 27) < 5).sum(axis=0) == 9)
        close(r[-1, 7::4], [25.604, 25.742, 25.963])
    a, ko, so, _ = audit("NEID")
    assert round(ko, 2) == K
    b, kh, sh, gh = audit("APOGEE")
    tol = max(5, 2 * np.hypot(so, sh))
    print("Speed difference and predeclared tolerance", abs(kh - ko), tol)
    assert abs(kh - ko) <= tol
    with np.load("sensitivity.npz") as d:
        print("Real K templates", d["stars"])
        close(d["stars"][:, 0], [24.09, 24.04, 24.37])
        test = best(d["pairs"].sum(axis=0))
        print("Pairwise masks", d["kept"], test, [best(z) for z in d["pairs"]])
        close(test[:2], [22, -26])
    with np.load("opposite.npz") as d:
        m, p = unpack(d, "c")
        c = opposite(m, p, round(gh, 2))
        print("Conditional C scan", c)
        assert c[0] == 114 and c[3] == 131
    physical(ko)
    print("Sensitivity bracket", companion(18.43, 0.55), companion(27, 0.95))
    close(companion(ko), 0.16743, 0.0001)
    ledger = pd.concat([a, b], ignore_index=True)
    if "--write" in sys.argv:
        ledger.to_csv(
            "velocities.csv", index=False, float_format="%.8f", lineterminator="\n"
        )
    ref = pd.read_csv("velocities.csv")
    assert ref.instrument.equals(ledger.instrument)
    close(ledger.iloc[:, 1:], ref.iloc[:, 1:], 0.002)
    print(
        "PASS · 176 comparison spectra, 18 optical visits, 11 reserved infrared visits. No individual C detection."
    )


if __name__ == "__main__":
    main()
