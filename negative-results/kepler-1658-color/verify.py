"""Compare common shapes between missions. Fit no TESS occultation timings."""

from test import *
from calibrate import floor


def fit(obs, shapes, options):
    a = samples(obs, 0)
    b = samples(obs, 0.495)
    poly, sap = options
    r = Profile(a, poly, sap)
    t = r.timing(shapes[0])
    q = Profile(b, poly, sap)
    return [r.estimate(shapes[0], t), q.estimate(shapes[1], t + shapes[2])], t


def prototype(obs):
    pri = Profile(samples(obs, 0))
    sh, *shape = pri.shape()
    sec = [*shape[:2], 0.0]
    lag = Profile(samples(obs, 0.495)).timing(sec) - sh
    return shape, sec, lag


def describe(rows):
    return np.array([combine(x) for x in rows])


from obtain import BASE
from pathlib import Path

OUT = BASE / "measurements.npz"
opts = [(1, False), (2, False), (1, True)]


def build():
    from aperture import check

    k = objects("early", "K")
    early = objects("early", "T")
    later = objects("reserve", "T")
    shapes = prototype(k)
    out = dict(
        shape=np.r_[shapes[0], shapes[1], shapes[2]],
        ap=check(),
        color=np.load(CACHE / "color.npy"),
    )
    for i, (name, obs) in enumerate(
        [
            ("kepler", k),
            ("early", early),
            ("later", later),
            ("all", early + later),
            ("short", objects("early", "S")),
        ]
    ):
        if i < 4:
            out[name + "_null"] = run_null(obs, *shapes[:2])
        for j, opt in enumerate(opts):
            rows, t = fit(obs, shapes, opt)
            for e, ev in enumerate(rows):
                out[f"{name}_{j}_{e}"] = ev
    with np.load(CACHE / "control.npz") as controls:
        out.update({"ctl_" + k: v for k, v in controls.items()})
    np.savez_compressed(OUT, **out)


def verify(x):
    from test import predictions

    controls = {k[4:]: v for k, v in x.items() if k.startswith("ctl_")}
    assert len(controls) == 8
    for k, v in controls.items():
        assert (
            abs(v[0] / float(catalog()[k]["period"]) - 1) < 0.002
            and min(v[12], v[19]) > 0
        )
        print(k, "blind P", v[0], "ratio", v[19] / v[12])
    f = floor(controls)
    np.testing.assert_allclose(f, [0.03757, 0.05724, 0.05294], atol=0.00001)
    predictions(x["color"], x["shape"][:3])

    def stats(name, i):
        y = describe([x[f"{name}_{i}_{e}"] for e in range(2)])
        if i == 0 and name != "short":
            a = x[name + "_null"]
            assert a.shape == (69, 12)
            y[:, 1] = np.maximum(y[:, 1], np.std(a[:, [0, 6]], axis=0, ddof=1))
            summary(a)
        print(name, i, y[:, [0, 1, 5]].round(2))
        return y

    for i in range(3):
        k, early, later, y, short = [
            stats(n, i) for n in ["kepler", "early", "later", "all", "short"]
        ]
        if i:
            continue
        np.testing.assert_allclose(y[:, 0], [1472.53, 144.72], atol=0.015)
        np.testing.assert_allclose(y[:, 1], [53.079, 74.38], atol=0.01)
        assert list(y[:, 5]) == [42, 46] and list(k[:, 5]) == [243, 251]
        assert later[0, 0] > k[0, 0] and min(early[1, 0], later[1, 0]) > 0
        q = np.array([1.09, 1.0])
        z = (y[:, 0] - q * k[:, 0]) / np.sqrt(
            y[:, 1] ** 2 + (q * k[:, 1]) ** 2 + (q * k[:, 0] * f[0]) ** 2
        )
        np.testing.assert_allclose(z, [0.511, 1.082], atol=0.001)
        print("Registered contrasts in total errors", z)
        for g in ("early", "later", "all"):
            a = x[g + "_null"]
            print(
                g,
                "3-error recoveries",
                [
                    (
                        a[:, j + 4]
                        > 3 * np.maximum(a[:, j + 5], np.std(a[:, j], ddof=1))
                    ).sum()
                    for j in (0, 6)
                ],
            )
    print("Uncorrected FFI apertures", x["ap"].round(2))
    print("Inconclusive. Neither eclipse passed its color test.")


if __name__ == "__main__":
    import sys

    if "--build" in sys.argv:
        build()
    with np.load(OUT, allow_pickle=False) as data:
        verify(data)
