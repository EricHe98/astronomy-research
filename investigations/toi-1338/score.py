"""Freeze the earlier calibration and score a three-event external test."""

import gzip
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from forecast import NAMES, PUBLISHED, ph_errors
from transits import SECTORS

PUB_ERR = 1440 * np.array([0.0104, 0.0132, 0.0183])
PUB_DURATION = np.array([7.84, 7.39, 10.00])


def dump(path, data):
    raw = json.dumps(data, allow_nan=False, separators=(",", ":")).encode()
    Path(path).write_bytes(gzip.compress(raw, mtime=0))


def load(path="prediction.json.gz"):
    return json.loads(gzip.decompress(Path(path).read_bytes()))


def upper(a, b):
    """Smallest inflation in the whitened eigenbasis covering both metrics."""
    L = np.linalg.cholesky(a)
    W = np.linalg.inv(L)
    e, v = np.linalg.eigh(W @ b @ W.T)
    return L @ ((v * np.maximum(1, e)) @ v.T) @ L.T


def ensemble(reference, variant):
    # Local timing Jacobian, expanded where 32 actual nonlinear refits
    # have a larger mean square prediction error around the plug-in forecast.
    out = []
    for j, row in enumerate(reference["fits"][3 + 3 * variant : 6 + 3 * variant]):
        mu = (np.array(row["t"][-3:]) - PUBLISHED) * 1440
        cov = np.array(row["predcov"])
        if variant < 2:
            boot = np.array(reference["refits"][j + 3 * variant])
            err = boot[:, :3] - mu
            cov = upper(cov, err.T @ err / len(err))
        out.append((mu, cov))
    return out


def likelihood(y, mu, cov, ix):
    d = (y - mu)[..., ix]
    c = cov[np.ix_(ix, ix)]
    return np.sum((d @ np.linalg.inv(c)) * d, axis=-1) + np.linalg.slogdet(c)[1]


def power(ref):
    for v in [0, 1]:
        forecasts = ensemble(ref, v)
        random = np.random.default_rng(25750)
        print("Wider regularization" if v else "Table scales")
        for label, (mu, cov) in zip(NAMES, forecasts):
            measurement = np.eye(3) * 8.4**2 + 4**2
            y = random.multivariate_normal(mu, cov + measurement, 16384)
            winners = []
            for ix in ([0, 1, 2], [1, 2], [0, 2], [0, 1]):
                scores = np.array([likelihood(y, m, c + measurement, ix) for m, c in forecasts])
                winners.append(np.argmin(scores, axis=0))
            good = np.array(winners) == NAMES.index(label)
            d = np.array([-1.0, 1.0, 0.0])
            print(
                label,
                "forecast",
                np.round(mu, 1),
                "+/-",
                np.round(np.sqrt(cov.diagonal()), 1),
                "interval",
                round(d @ mu, 1),
                round(np.sqrt(d @ cov @ d), 1),
                "correct full / every deletion",
                np.round([good[0].mean(), np.all(good, axis=0).mean()], 3),
            )


def evaluate(ref, test):
    times = []
    errors = []
    for i, s in enumerate(SECTORS[10:], 10):
        fits = test[str(s)]["fits"]
        f = fits["sap"]
        if not f or not f["hit"]:
            print("No three-event decision. Lost sector", s)
            return
        times.append(f["mid"])
        errors.append(ph_errors(fits, i)[0])
    delta = (np.array(times) - PUBLISHED) * 1440
    data = np.diag(np.square(errors)) + 4**2
    z = delta / np.sqrt(data.diagonal() + PUB_ERR**2)
    print(
        "minutes",
        np.round(delta, 2),
        "sigma",
        np.round(z, 2),
        "Bonferroni",
        np.round(np.minimum(1, 6 * ndtr(-abs(z))), 5),
    )
    # Worst possible forecast variance for the prespecified difference
    # allows the two published marginal errors to be perfectly anticorrelated.
    print(
        "first interval difference and worst error",
        round(delta[1] - delta[0], 2),
        round(np.sqrt(sum(np.square(errors[:2])) + PUB_ERR[:2].sum() ** 2), 2),
    )
    for v in range(3):
        forecasts = ensemble(ref, v)
        for ix in ([0, 1, 2], [1, 2], [0, 2], [0, 1]):
            scores = np.array([likelihood(delta, m, c + data, ix) for m, c in forecasts])
            print(
                v, ix, "relative -2 log predictive density", np.around(scores - scores.min(), 2)
            )
        print(
            "chi",
            np.round(
                [(delta - m) @ np.linalg.solve(c + data, delta - m) for m, c in forecasts], 2
            ),
        )


def freeze():
    from obtain import C, controls, stamp
    from transits import light, original

    def read(name):
        return json.loads((C / (name + ".json")).read_bytes())

    fits = read("forecasts")
    assert len(fits) == 12 and all(r["ok"] for r in fits)
    assert not Path("test.json.gz").exists(), "Do not replace a frozen forecast after unsealing"
    fields = {}
    for i, s in enumerate(SECTORS[:10]):
        fields[str(s)] = {"target": stamp(original(i)), "alternate": stamp(original(i, "pdc"))}
        if i:
            fields[str(s)].update(
                {str(k): stamp(light(C / f"s{s}_{k}.fits")) for k in controls(s)}
            )
    info = {
        "calibration": read("calibration"),
        "rv": read("rv"),
        "fits": fits,
        "refits": read("bootstrap"),
        "no_outer": read("rivals"),
        "digests": fields,
    }
    assert np.shape(info["refits"]) == (6, 32, 6)
    power(info)
    dump("prediction.json.gz", info)


if __name__ == "__main__":
    import sys

    if "--freeze" in sys.argv:
        freeze()
    else:
        ref = load()
        power(ref)
        if Path("test.json.gz").exists():
            evaluate(ref, load("test.json.gz"))
