"""Cache-free verification of the orbit, alternatives and cross-checks."""

import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from pathlib import Path
import numpy as np
import pandas as pd


def main():
    os.chdir(Path(__file__).resolve().parent)
    import bench, orbit, measure, triple, physics, empirical, red, photometry, timing, shape
    from obtain import visits

    v = visits()
    assert v.groupby("group").size().to_dict() == dict(
        cal=119, field=99, control=200, fit=17, reserve=8
    )
    assert set(v.query('group=="reserve"').path.str.split("/").str[2]) == {"7441"}
    bench.run(np.load("standards.npz"))
    assert bench.field(np.load("fields.npz")) == [0, 2, 2]
    assert bench.field(np.load("diluted.npz")) == [0, 6, 7]
    measure.audit()
    joint, chip, models, phase = triple.summarize()
    np.testing.assert_allclose(
        joint, [-12.846, -12.162, -9.130, 47.899, 111.770], atol=0.004
    )
    assert abs(phase[-1]) < 0.4 and np.all(abs(chip[:, 4] - 112) < 3.1)
    v = triple.table()
    np.testing.assert_allclose(v, pd.read_csv("velocities.csv"), rtol=1e-7, atol=0.003)
    assert (v.scale_B <= 0).sum() == 1
    print(
        "Local speed scatter",
        np.sqrt(
            (
                (
                    v[["local_A", "local_B", "local_C"]].values
                    - v[["model_A", "model_B", "model_C"]].values
                )
                ** 2
            ).mean(axis=0)
        ),
    )
    gains = empirical.sensitivity()
    assert (
        (gains[:, 0] > gains[:, 1]).all()
        and gains[0, 0] < 0
        and abs(gains[2, 0] - 337.3) < 1
    )
    g = np.load("red.npz")
    w = red.run(g)
    assert w[0, 3] == 350 and w[0, 4] == 83 and w[0, 0] < 0
    assert red.sensitivity(g)[0, 2] == 86
    d = np.load("events.npz")
    v = photometry.series(d)
    np.testing.assert_allclose(v[:, 0], [0.089159, 0.143039, 0.148029], atol=1e-5)
    assert v[1, 0] - v[0, 0] > 3 * np.hypot(v[0, 2], v[1, 2])
    l = photometry.summarize(d["near"])
    for a in (l[1:18], l[18:28], l[28:]):
        ratio = a[:, 5] / a[:, 2]
        print(
            "Sector ratio range, scatter",
            ratio.min(),
            ratio.max(),
            np.std(ratio, ddof=1),
        )
    assert np.all(l[18:28, 5] / l[18:28, 2] > 0.12)
    y = photometry.amplitudes(d)
    assert abs(y[0, 2] + 753.43) < 0.02
    clock = timing.timing(d)
    print("Timing (minutes)", clock.round(3))
    _, z, f = timing.clocks(clock)
    assert abs(z[2] - 0.22676) < 0.001 and abs(f[2] - 0.19523) < 0.001
    shape.sweep(d)
    data = d["near"][d["near"][:, 0] < 0]
    for limb in [0, 0.1, 0.22, 0.32, 0.4]:
        a, r = shape.fit(data, v=limb)
        print("Limb, sizes, third light, rms ppm", limb, a[[0, 1, 5]], r)
        assert 0.106 < a[0] < 0.111 and 0.337 < a[1] < 0.36
    physics.calc(*joint[3:5], d["colour"])
    assert abs(physics.physical(*joint[3:5])[0] - 0.42855) < 0.0001
    print("PASS: six calibrators, 17 + 8 APOGEE, 35 RVS, Kepler and ten TESS sectors.")


if __name__ == "__main__":
    main()
