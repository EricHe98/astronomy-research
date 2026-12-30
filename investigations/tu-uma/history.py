"""Retrospective refit of historical maxima. Times in HJD minus 2400000.5."""

import numpy as np, pandas as pd
from scipy.optimize import least_squares
from pulse import phase, delays, E2, compare
from sky import ROOT
from motion import L2
from forecast import jk


def archive():
    from obtain import download, C, io

    path = download(
        C / "liska.tsv",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A+A/589/A94&-out.all&-out.max=500",
        {},
        b"J/A+A/589/A94",
    )
    text = path.read_text(encoding="utf8").split("#Table")[3]
    assert "Maxima timings of TU UMa" in text
    d = pd.read_csv(
        io.StringIO(text[text.index("recno\tHJD") :]), sep="\t", skiprows=[1, 2]
    )
    assert len(d) == 253
    t = d.HJD.values - 2400000.5
    k = np.rint(phase(t))
    y = (t - baseline(k)) * 86400
    assert np.max(abs(y)) < 4000
    pd.DataFrame(
        {"cycle": k.astype(int), "oc_seconds": y, "method": d.Met.str.strip()}
    ).to_csv(ROOT / "maxima.csv", index=False, float_format="%.5f", lineterminator="\n")


def baseline(k):
    return E2[0] + k * (E2[1] + E2[2] * k)


def predict(k, p):
    x = k / 10000.0
    return np.polynomial.polynomial.polyval(x, p[:-5]) + 86400 * delays(
        baseline(k), p[-5:]
    )


def refit(d, degree=2, extra=None):
    # Parameters ending with P, e, T0, omega, projected reflex semimajor axis.
    k = d.cycle.values
    w = (
        86400
        * d.method.map(
            {
                "pg": 0.0066,
                "pe": 0.0024 if (d.method == "pg").any() else 0.0020,
                "ccd": 0.0017,
                "dslr": 0.0017,
            }
        ).values
    )

    def residual(p):
        r = (d.oc_seconds.values - predict(k, p)) / w
        if extra is not None:
            cycles, dt, sig = extra
            r = np.r_[r, (np.diff(predict(cycles, p))[0] - dt) / sig]
        return r

    start = np.r_[np.zeros(degree + 1), L2]
    lo = np.r_[np.full(degree + 1, -np.inf), 7000, 0.2, 46000, 100, 1.0]
    hi = np.r_[np.full(degree + 1, np.inf), 10000, 0.93, 48000, 260, 6.0]
    r = least_squares(
        residual, start, bounds=(lo, hi), x_scale="jac", ftol=1e-11, xtol=1e-11
    )
    assert r.success
    return r.x, r.fun @ r.fun, np.linalg.inv(r.jac.T @ r.jac)


def historical(d, degree=2, span=730.5):
    t = pd.read_csv(ROOT / "pulses.csv.gz").groupby("sector").mjd.mean().values
    cycles = phase(t)
    z = np.floor((baseline(d.cycle.values) - 44000) / span).astype(int)
    p, cost, cov = refit(d, degree)

    def details(p):
        return np.r_[p[-5:], np.diff(predict(cycles, p))]

    draws = np.stack([details(refit(d[z != j], degree)[0]) for j in np.unique(z)])
    off = np.diff(predict(cycles, p))[0]
    err = np.sqrt(np.diag(jk(draws)))
    return p, cost, err, draws, off


if __name__ == "__main__":
    archive()
    d = pd.read_csv(ROOT / "maxima.csv")
    for a in [d[d.method != "pg"], d]:
        for b in [2, 3]:
            p, c, err, draws, offset = historical(a, b)
            print(
                len(a),
                b,
                c,
                np.round(p, 4),
                offset,
                err.round(3),
                len(draws),
                np.percentile(draws[:, -1], [0, 100]),
            )


def future(d):
    # Quadratic and cubic alternatives forced to include the modern shift.
    times = pd.read_csv(ROOT / "pulses.csv.gz")
    t = times.groupby("sector").mjd.mean().values
    cycles = phase(t)
    shift, error = compare(times)[:2]
    return [refit(d, k, (cycles, shift, error))[:2] for k in [2, 3]]
