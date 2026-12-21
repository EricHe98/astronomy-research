"""Can another cycle count, an unchanging orbit or a smooth wave predict the dips?"""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.special import ndtr

from archive import P, series, target
from clock import distances, eph, estimate, measured, seal
from validate import test

E0, P0, S0 = seal["epoch"]


def robust(r):
    return np.sign(r) * np.sqrt(5 * np.log1p(r * r / 4.0))


def dev(q, pred):
    return np.sum(robust((q.loss - pred) / q.error) ** 2)


def anchor(r):
    u = (E0 - r.mid) / r.b
    phase = r.offset + u * (r.n + u * (r.q + u * r.jerk))
    p = r.b / (r.n + u * (2 * r.q + 3 * r.jerk * u))
    t = E0 - (phase - 2 * np.rint(phase / 2)) * p
    return t, p, r.pdot, r.even, r.odd, r.zero, r.sigma


def profile(t, dt, t0, p, s, even, odd, zero, sigma):
    d, k = distances(t, t0, p, s)
    amplitude = np.where(k % 2, odd, even)
    return zero + amplitude * np.sqrt(2 * np.pi) * sigma / dt * (
        ndtr((d + 0.5 * dt) / sigma) - ndtr((d - 0.5 * dt) / sigma)
    )


def refine(q, seed, fixed=False):
    t, dt, y, e = (q[k].to_numpy() for k in ["t", "dt", "loss", "error"])
    t0, p, s = seed[:3]
    scale = np.array([1.0, p / 1.0e8, (p / 1.0e8) ** 2 * 2.0])

    def unpack(z):
        b = np.array([z[0], z[1], 0.0 if fixed else z[2]])
        return (*(np.array([t0, p, 0.0 if fixed else s]) + b * scale), *z[-4:])

    def resid(z):
        return robust((profile(t, dt, *unpack(z)) - y) / e)

    n = 2 if fixed else 3
    z = np.r_[np.zeros(n), seed[3:]]
    lo = np.r_[-np.repeat([40.0, 50.0, 100.0][:n], 1), 0.0, 0.0, -0.12, 2.8]
    hi = np.r_[np.array([40.0, 50.0, 100.0][:n]), 1.05, 1.05, 0.12, min(0.15 * p, 70.0)]
    z = z.clip(lo, hi)

    def jac(z):
        h = np.r_[np.full(n, 0.001), 0.00002, 0.00002, 0.00002, 0.0004]
        r = resid(z)
        return np.stack([(resid(z + d) - r) / step for d, step in zip(np.diag(h), h)], axis=1)

    opt = least_squares(resid, z, jac=jac, bounds=(lo, hi), x_scale="jac", max_nfev=75, ftol=2.0e-7)
    return dict(
        zip(["epoch", "p", "dp", "even", "odd", "zero", "sigma"], unpack(opt.x)), cost=2 * opt.cost
    )


def external(h, row):
    b = h.copy()
    pred = profile(
        b.t.to_numpy(),
        b.dt.to_numpy(),
        *[row[k] for k in ("epoch", "p", "dp", "even", "odd", "zero", "sigma")],
    )
    b["pred"] = -np.log(np.clip((1.0 - pred) / (1.0 - row["zero"]), 0.01, 1.0))
    return test(b, run=False).get("gain", 0.0)


def compare():
    q = measured(series(target()))
    decam = pd.read_csv(P / "decam.csv")
    seeds = pd.read_csv(P / "cycles.csv")
    rows = []
    for r in seeds.itertuples():
        a = refine(q, anchor(r), not r.variable)
        a["label"] = "curved" if r.variable else "steady"
        a["rank"] = r.Index + 1
        rows.append(a)
    # Also refit explicit local aliases missed if only strong seeds survive.
    for m in [1.0, 0.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]:
        for fixed in [True, False]:
            offsets = np.arange(-90.0, 95.0, 15.0) if fixed else [0.0]
            for o in offsets:
                # Centre initial epochs on different parts of the expected
                # accumulated timing residual for the local steady model.
                for k in range(max(1, int(m))):
                    a = refine(
                        q, [E0 + o + k * P0, m * P0, m * S0, 0.39, 0.39, -0.007, 7.33], fixed
                    )
                    a["label"] = "steady" if fixed else "multiple"
                    a["rank"] = -m
                    rows.append(a)
    z = pd.DataFrame(rows).sort_values("cost").reset_index(drop=True)
    # Integer even/odd eclipses make an exact half-spacing description
    # possible with one depth zero. Group those equivalent predictions.
    z["same_family"] = ((abs(z.p - P0) < 0.0006) | (abs(2 * z.p - P0) < 0.0006)) & (z.dp != 0.0)
    z["decam"] = [external(decam, a) for a in z.to_dict("records")]
    z.to_csv(P / "periods.csv", index=False)
    rivals = [
        z.iloc[0],
        z[~z.same_family].iloc[0],
        z[z.dp == 0.0].iloc[0],
        z[(abs(z.p - P0) < 0.0006) & (z.dp == 0.0)].iloc[0],
        z[z.p > 1800].iloc[0],
    ]
    print("best, rival, steady, local steady, long spacing")
    print(pd.DataFrame(rivals).to_string(index=False))
    print("null", dev(q, q.loss.median()))
    for a in (series(target()), series(target(), corrected=True), series(target(), strict=True)):
        b = measured(a)
        v, chi, cv = estimate(b, "gauss", same=True)
        print("N", len(b), eph(v), np.round(v[3:7], 4), "cost", round(chi, 1), flush=True)


if __name__ == "__main__":
    compare()
