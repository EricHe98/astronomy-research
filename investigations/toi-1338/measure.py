"""Obtain sealed sectors only after the historic forecast commit."""

import numpy as np

from calibrate import concise, eclipse, series
from score import dump, evaluate, load
from transits import ALL_CENTERS, ALL_SECTORS, fit, light, original


def window(series, i):
    return series[:, abs(series[0] - ALL_CENTERS[i]) < 0.81]


def unseal():
    from concurrent.futures import ThreadPoolExecutor

    from astropy.io import fits

    from obtain import NEW, fficube, field, file, manifest, stamp
    from sky import FAMILIES, motion

    forecast = load()
    assert len(forecast["refits"]) == 6
    meta = manifest()
    assert set(NEW).issubset(meta), "Missing a scheduled two-minute product"
    audit = {}

    def get(s):
        if s in meta:
            path = file(s, meta)
            with fits.open(path) as h:
                assert h[0].header["TICID"] == 260128333 and h[0].header["SECTOR"] == s
                t = h[1].data["TIME"].astype(float)
                source = meta[s]
        else:
            t, _q, _f, x, y, first = fficube(s)
            source = "FFI at " + str(np.round(first + [x, y], 2))
        return [float(np.nanmin(t)), float(np.nanmax(t)), len(t), source]

    with ThreadPoolExecutor(4) as pool:
        for s, entry in zip(NEW, pool.map(get, NEW)):
            audit[str(s)] = entry
            print(s, entry, flush=True)
    last = max(r[1] for r in audit.values())
    f = motion(FAMILIES[1], end=last + 0.1)
    t = np.arange(min(r[0] for r in audit.values()), last, 0.05)
    a = f(t)
    r = a[:, 2] - a[:, 0]
    q = (r[:, :2] * r[:, 3:5]).sum(1)
    k = np.where((q[1:] >= 0) & (q[:-1] < 0) & (r[1:, 2] > 0))[0]
    # Count only projected minima near the stellar disk. S98 covers a
    # fourth crossing in its two-orbit extension. Score that separately.
    k = k[np.linalg.norm(r[k, :2], axis=1) < 0.012]
    assert len(k) == 4 and np.all(abs(t[k] - ALL_CENTERS[-4:]) < 0.12)
    out = {}
    stamps = {}
    for i, s in enumerate(ALL_SECTORS):
        a = original(i)
        for mode in ("sap", "pdc"):
            stamps[str(s) + "_" + mode] = window(original(i, mode), i)
        if i < 10:
            assert stamp(a) == forecast["digests"][str(s)]["target"]
            continue
        comp = series(i)
        print(s, comp["sap"], flush=True)
        peers = {}
        for path in field(s):
            data = light(path)
            peers[path.stem] = {"digest": stamp(data), "result": concise(fit(data, i), i)}
        out[str(s)] = {"fits": comp, "eclipses": eclipse(a), "field": peers, "digest": stamp(a)}
    np.savez_compressed("windows.npz", **stamps)
    out["coverage"] = audit
    dump("test.json.gz", out)
    evaluate(forecast, out)


if __name__ == "__main__":
    unseal()
