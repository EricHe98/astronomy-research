"""Compare fixed TESS eclipse predictions. Scores share the same photons."""

import numpy as np
from rivals import coefficient, load_data, wave
from timing import DAY
from validation import FORECAST


def compare(v, m=FORECAST):
    # For each fixed template optimize just one nonnegative amplitude.
    def trial(model, shift):
        u, w = np.sum([coefficient(a, wave(a, model, shift)) for a in v.values()], axis=0)
        return dict(shift_s=shift, xy=u, xx=w, gain=max(0, u)**2/w)

    old = dict(m, period=0.0289 * DAY)
    twice = dict(m, period=2*m["period"])
    trials = dict(fixed=[trial(m, 0)],
                  vsx=[trial(old, old["period"]*k/120) for k in range(120)],
                  half_period=[trial(dict(m, period=m["period"]/2), 0)],
                  alternating=[trial(twice, j*m["period"]) for j in (0, 1)])
    print("Best chi-square gains over flat", {k: max(x["gain"] for x in rows)
                                              for k, rows in trials.items()})
    return trials


if __name__ == "__main__":
    compare(load_data())
