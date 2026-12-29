"""Blind positive controls using entire Kepler long cadence series."""

import numpy as np
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter


def search(seq):
    t = []
    f = []
    for arr in seq:
        tt = arr[:, 0]
        flux = arr[:, 1]
        m = median_filter(flux, size=39, mode="nearest")
        t.extend(tt.tolist())
        f.extend((flux / m - 1).tolist())
    t = np.asarray(t)
    ff = np.asarray(f)
    # Along the edges the filter uses repeated endpoint values.
    ss = BoxLeastSquares(t - t.min(), ff)
    freq = np.linspace(1 / 5.5, 1, 70001)
    q = ss.power(1 / freq, [0.052, 0.085, 0.13, 0.19], oversample=4, objective="snr")
    j = np.argmax(q.power)
    return np.r_[
        q.period[j], t.min() + q.transit_time[j], q.duration[j], q.depth[j], q.power[j]
    ]


def controls():
    from obtain import keys, read

    results = {}
    for name in [
        "HAT-P-7",
        "TrES-2",
        "Kepler-76",
        "Kepler-4",
        "Kepler-5",
        "Kepler-6",
        "Kepler-7",
        "Kepler-12",
    ]:
        want = [z for z in keys("control") if z[0] == name and z[1] == "K"]
        results[name] = search([read(k)[0] for k in want])
        print(name, results[name], flush=True)
    return results


from obtain import catalog, keys, read, TARGET, CACHE
from events import windows, Profile, combine, refine


def transfer(name):
    row = catalog()[name]
    obs = {
        m: [(k[2], *read(k)) for k in keys("control") if k[0] == name and k[1] == m]
        for m in "KT"
    }
    row = refine(row, obs["K"])
    a = {m: np.vstack([windows(row, d, h, b) for b, d, h in obs[m]]) for m in "KT"}
    s, *shape = Profile(a["K"]).shape()
    out = [float(row["epoch"]), float(row["period"]), s, *shape]
    for poly, sap in [(1, False), (2, False), (1, True)]:
        for m in "KT":
            r = Profile(a[m], poly, sap)
            t = r.timing(shape)
            out.extend([t, *combine(r.estimate(shape, t))])
    return np.array(out)


def table(blind):
    result = {}
    for name, r in catalog().items():
        if name == TARGET:
            continue
        x = transfer(name)
        assert (
            abs(blind[name][0] / float(r["period"]) - 1) < 0.002
            and min(x[7], x[14]) > 0
        )
        result[name] = np.r_[blind[name], x]
        print(
            name,
            round(blind[name][0], 7),
            "P,D",
            x[1],
            x[7:9].round(1),
            x[14:16].round(1),
            "ratios",
            (x[14::14] / x[7::14]).round(4),
            flush=True,
        )
    return result


def floor(results):
    y = np.stack([v[19::14] / v[12::14] for v in results.values()])
    return np.sqrt(np.mean((y - 1) ** 2, axis=0))


if __name__ == "__main__":
    result = table(controls())
    np.savez(CACHE / "control.npz", **result)
    print(floor(result))
