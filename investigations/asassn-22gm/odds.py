"""Conditional prediction odds. No population probabilities are inferred."""

import numpy as np
from rivals import coefficient, load_data, wave
from scipy.special import log_ndtr, logsumexp
from timing import DAY
from validation import FORECAST


def evidence(v, model, shift, inflate=2.0):
    # Use a half-normal prior on the positive loss in electrons/second,
    # independent of phase. Project every model through the same reduction.
    cell = [coefficient(a, wave(a, model, shift)) for a in v.values()]
    num, den = np.sum(cell, axis=0) / inflate**2
    prior_scale = 5.0
    q = den + 1 / prior_scale**2
    h = num / np.sqrt(q)
    return np.log(2) - 0.5 * np.log(q * prior_scale**2) + 0.5 * h * h + log_ndtr(h)


def logmean(stats):
    return logsumexp(stats) - np.log(len(stats))


def compare(v, m=FORECAST):
    half = dict(m, period=m["period"] / 2)
    double = dict(m, period=m["period"] * 2)
    old = dict(m, period=0.0289 * DAY)
    logs = dict(
        fixed=evidence(v, m, 0),
        steady=0.0,
        vsx=logmean([evidence(v, old, p * old["period"] / 120) for p in range(120)]),
        twice_as_often=evidence(v, half, 0),
        alternating=logmean([evidence(v, double, j * m["period"]) for j in (0, 1)]),
    )
    print("conditional log ratios", logs)
    # A neighbor not separated in TESS, a co-located third body or a
    # rotating obscurer with the exact same waveform is observationally
    # indistinguishable by construction. Give that family explicit weight.
    for on, same in [(0.50, 0.05), (0.05, 0.20)]:
        weights = [on, same] + [(1 - on - same) / 4] * 4
        evidence_list = [logs["fixed"]] + list(logs.values())
        posterior = np.log(weights) + evidence_list
        print(
            "same-clock physical alternatives",
            weights[:2],
            np.exp(posterior - logsumexp(posterior)),
        )
    # A likelihood ratio for the clock alone, pooling the degenerate
    # sources. This does not assign a composition to either star.
    print("clock vs four rivals", logs["fixed"] - logmean(list(logs.values())[1:]))


if __name__ == "__main__":
    compare(load_data())
