"""Offline optical prediction test. Use --audit for injections and stress tests."""

import argparse
import hashlib
from pathlib import Path

import numpy as np

from assess import controls, report, summary_controls
from hubble import hst_audit, timing_test
from obtain import BENCH, GROUPS, REF, SECTORS, STAR, read
from waves import HST, Design, basis, blind, masked, predict

SHA = "202164790acafc80c83b90f245bc0ec76197dddab6ee68c91d1b73044afeb3b3"


def packet():
    path = Path("photometry.npz")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA
    with np.load(path, allow_pickle=False) as a:
        data = dict(a)
    for group in GROUPS.values():
        for tic, sectors in group.items():
            for s, (t, y) in read(data, tic, sectors).items():
                prefix = f"{tic}_{s}_"
                assert np.isfinite(y).all() and np.all(np.diff(t) > 0)
                assert len(str(data[prefix + "sha"])) == 64
                assert f"-s{s:04d}-{tic:016d}-" in str(data[prefix + "name"])
                if tic in REF:
                    np.testing.assert_array_equal(
                        data[prefix + "meta"][2:4], data[f"{STAR}_{s}_meta"][2:4]
                    )
    h = {k[4:]: a for k, a in data.items() if k.startswith("hst_")}
    assert len(set(h["id"])) == 276 and np.all(np.diff(h["time"]) > 0)
    np.testing.assert_allclose(h["blue"] + h["red"], h["blue+red"], rtol=1e-12)
    return data, h


def confirm(a, b, eps=0.0001):
    np.testing.assert_allclose(a, b, rtol=0, atol=eps)


def main(audit):
    data, h = packet()
    freq, amp = blind(read(data, BENCH, [15, 16]))
    print("Blind benchmark", freq, amp)
    confirm(freq, [20.19096, 21.99969], 0.03)
    assert abs(amp[1] / amp[0] / (1.080 / 1.585) - 1) < 0.20
    if audit:
        radius, hits = summary_controls(*controls(data))
        confirm(radius, 7.505, 0.01)
        np.testing.assert_array_equal(hits, [0, 736, 768])
    z = read(data, STAR, SECTORS)
    assert sum(masked(t).sum() for t, _ in z.values()) == 81672
    assert sum(len(Design(a).t) for a in z.values()) == 81119
    for t, _ in z.values():
        confirm(basis(t) @ HST, predict(t), 1e-7)
    meta = np.stack([data[f"{STAR}_{s}_meta"] for s in z])
    print("Sector, total, accepted, crowding fraction, aperture fraction")
    print(meta[:, [1, 4, 5, 6, 7]])
    confirm(np.sum(meta[:, 4:6], 0), [105417, 93711])
    for idx, scale in [
        ([24, 25], 0.039),
        ([51, 52], 0.024),
        ([78, 79], 0.048),
        (SECTORS[2:], 0.036),
        (SECTORS, 0.037),
    ]:
        print("Sectors", idx)
        r = report({s: z[s] for s in idx})
        confirm(r["scale"], scale, 0.0006)
        if len(idx) == 4:
            confirm(r["scale_pad"], 0.363, 0.001)
            assert r["scale"] + r["scale_pad"] < 0.41
    confirm(r["amplitude"], [1.877, 1.727], 0.001)
    confirm(r["limits"], [19.76, 18.16], 0.01)
    confirm([r["sigma"][-1], r["scale_pad"]], [0.07575, 0.1947])
    assert r["n_delete"] == 29 and r["denom"] == 170
    confirm(r["rank"], [121, 129])
    from velocity import check as velocity_check

    velocity_check()
    maxima, leak = timing_test(z)
    print("Apsidal grid maxima (abs scale, amplitudes), planet leakage ppm", maxima, leak)
    confirm(maxima, [0.108, 4.59, 4.58], 0.006)
    confirm(leak, [0.035, 0.032], 0.001)
    diag = hst_audit(h)
    confirm(diag[[0, 2, 3, 5, 6, 7]], [192, 42.82, 39.73, 17.46, 0.876, 40.06], 0.01)
    if audit:
        from alternatives import (
            amplitude_check,
            contrast,
            local,
            robustness,
            transfer_grid,
        )

        for window, expect in [((0.89721, 1.29721), -0.311), ((0.4, 1.3), -0.022)]:
            for asym in (False, True):
                n, m, val, err = local(z, window, asymmetry=asym)
                print(
                    "window, asymmetry, cycles, points, scale + 4 quadratures, errors",
                    window,
                    asym,
                    n,
                    m,
                    val,
                    err,
                )
                assert n == 22
                if not asym:
                    confirm(val[0], expect, 0.001)
        contrast()
        v, base = amplitude_check(z)
        confirm(r["v"], v.mean(0))
        robustness(data, v, base)
        grid = transfer_grid(z, base)
        assert grid.shape == (729, 3)
        confirm(np.max(grid[:, 2]), 0.474, 0.001)
    print(
        "PASS",
        "including controls and stress tests"
        if audit
        else "optical prediction and differential WFC3 replay",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    main(parser.parse_args().audit)
