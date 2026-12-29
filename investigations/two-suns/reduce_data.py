"""Create optional reduced archive products. Does not modify the checked-in replay."""

from pathlib import Path
import csv
from ground import collect
import numpy as np
from obtain import CACHE, KIC
from orbits import predictions
from calibrate import calibrate, diluted
from eclipses import times, events
from sensitivity import perturbations


def windows(n, x, mode):
    # Original first and last timestamps keep opportunities within gaps on the ledger.
    blocks = [x[:1], x[-1:]] + [a for k, c, a in events(n, x, mode)]
    return np.unique(np.vstack(blocks), axis=0)


def lows(x):
    t, y, _, _, _, q, group, _ = x.T
    z = y.copy()
    for j in np.unique(group):
        m = group == j
        z[m] /= np.nanmedian(y[m])
    return np.array([t, z])[:, (q == 0) & (z < 0.9)]


def brief(rows):
    return np.array(
        [
            [r[k] for k in ["k", "cycle", "group", "sec", "err"]]
            for r in rows
            if r["status"] == "ok"
        ]
    )


def window_rows(n, x, mode):
    for v in times(n, x, mode):
        if v["status"] == "gap":
            continue
        yield [
            n,
            mode,
            v["k"],
            v["cycle"],
            v["group"],
            v["points"],
            v["status"],
            f"{v['base']:.8f}",
        ] + [f"{v[k]:.6f}" if k in v else "" for k in ("sec", "err", "depth")]


def make(reuse=False):
    from spectra import rerun, KECK

    CACHE.mkdir(parents=True, exist_ok=True)
    d = {"cal": np.load(CACHE / "mocks.npy") if reuse else calibrate()}
    ledger = []
    for n in KIC:

        def get(key):
            return np.load(CACHE / f"{n}-{key}.npy")

        d[f"ztf{n}"] = get("ztfall") if reuse else collect(n)
        lc = get("lc")
        t = get("tess")
        d[f"lows{n}"] = lows(lc)
        for mode in ("lc", "tess", "sc", "fast"):
            x = get(mode)
            ledger.extend(window_rows(n, x, mode))
            d[f"{mode}{n}"] = (
                windows(n, x, mode)
                if mode in ("lc", "tess")
                else brief(times(n, x, mode, split=True))
            )
        d[f"fake{n}"] = np.array(list(diluted(n, t, times(n, t, "tess", split=True))))
        d[f"width{n}"] = (
            get("profile")
            if reuse
            else np.array(
                list(diluted(n, t, times(n, t, "tess", split=True), profile_err=True))
            )
        )
        if reuse:
            d[f"motion{n}"] = np.array(
                [get("prec" + k) for k in ("none", "bare", "full")]
            )
            d[f"shift{n}"] = get("perturb")
            d[f"extend{n}"] = np.array([get("extendbare"), get("extendfull")])
            h = np.load(KECK / f"fit{n}.npz")
            rv, keys = h["data"], h["koaid"]
        else:
            d[f"motion{n}"] = np.array(
                [predictions(n, 0.0, False), predictions(n, 0.0), predictions(n)]
            )
            d[f"shift{n}"] = np.array(list(perturbations(n)))
            d[f"extend{n}"] = np.array([predictions(n, m, end=11500.0) for m in [0, 1]])
            rv, keys = rerun(n)
        d[f"keck{n}"] = rv
        d[f"files{n}"] = keys
    with (CACHE / "timings.csv").open("w", encoding="utf8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "binary cadence secondary cycle quarter_or_sector usable status reference_BJD_TDB_minus2450000 delay_s local_err_s depth".split()
        )
        w.writerows(ledger)
    np.savez_compressed(CACHE / "evidence.npz", **d)


if __name__ == "__main__":
    make()
