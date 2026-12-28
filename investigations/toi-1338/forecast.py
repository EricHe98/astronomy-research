"""Forecast tests with held-out seasons. Run under Linux or use sky.motion."""

import ctypes
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np

from sky import ANCHOR, FAMILIES, NAMES, RADII, init, motion, refine


@lru_cache(None)
def library():
    with tempfile.TemporaryDirectory() as folder:
        out = Path(folder) / "sky.so"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-ffp-contract=off",
                "-shared",
                "-fPIC",
                "integrate.cpp",
                "-o",
                str(out),
            ],
            check=True,
        )
        lib = ctypes.CDLL(str(out))
        d = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        lib.advance.argtypes = [ctypes.c_int, d, d, d, ctypes.c_double, d]
        lib.advance.restype = None
        return lib


def fast(a, step=0.20):
    state, m = init(a)

    def fn(t):
        t = np.ascontiguousarray(t, dtype=float)
        assert np.all(np.diff(t) > 0)
        out = np.empty((len(t), 4, 6))
        library().advance(len(t), t, state.copy(), m, step, out)
        return out

    return fn


def check():
    for j, a in enumerate(FAMILIES):
        ref = refine(motion(a), a, ANCHOR, RADII[j])
        print(NAMES[j], flush=True)
        for step in [0.32, 0.2, 0.12, 0.08]:
            zz = refine(fast(a, step), a, ANCHOR, RADII[j])
            print(step, abs(ref - zz).max(0) * [86400, 1, 1, 1], flush=True)


import json

from sky import acceleration, events


def observable(a, radius, rvtime, et, step=0.15, extend=False):
    # All integration times kept fixed during differentiation.
    from transits import CENTERS

    times = np.r_[CENTERS,4025.6] if extend else CENTERS
    L=len(times)
    t = np.r_[times, rvtime, et]
    order = np.argsort(t)
    states = fast(a, step)(t[order])[np.argsort(order)]
    m = init(a)[1]
    geo = events(states[:L], m, radius)
    tc = geo[:, 0] + times
    dur = 48 * np.sqrt(np.maximum(0, (1.0525) ** 2 - geo[:, 1] ** 2)) / geo[:, 2]
    star = states[L : L + len(rvtime)]
    pos = star[:, :, :3]
    # z points towards the observer. First order light-time correction,
    # transverse Doppler and variable gravitational redshift in m/s.
    v = star[:, 0, 3:] * 149597870700 / 86400
    c = 299792458.0
    rv = -v[:, 2] - acceleration(pos, m)[:, 0, 2] * pos[:, 0, 2] * (149597870700 / 86400) ** 2 / c
    rv += (v * v).sum(1) / (2 * c)
    rv += (
        (0.0002959122082855911 * m[1:] / np.linalg.norm(pos[:, 1:] - pos[:, :1], axis=2)).sum(1)
        * (149597870700 / 86400) ** 2
        / c
    )
    eclipse = events(states[L + len(rvtime) :], m, radius, body=1)[:, 0] * 1440
    return tc, dur, rv, eclipse


def data():
    from score import load
    record=load()
    rows=record['calibration']
    phot = [r["fits"] for r in rows.values() if r["fits"]["sap"]["hit"]]
    e = np.array([r[1:3] for row in rows.values() for r in row["eclipses"] if r[0] == "A"])
    rv = np.array(
        [r[:4] for r in record["rv"] if not r[-1]]
    ).T
    return phot, e, rv


def raw():
    _phot, e, (inst, time, vel, err) = data()
    for j, a in enumerate(FAMILIES):
        tc, _dur, rv, es = observable(a, RADII[j], time, e[:, 0])
        print(NAMES[j], np.round((tc[-3:] - [3744.4534, 3836.9195, 3932.7322]) * 1440, 1))
        print("stellar", np.round(es - e[:, 1], 2))
        for i in range(3):
            k = inst == i
            d = (vel - rv)[k]
            offset = np.average(d, weights=1 / err[k] ** 2)
            print(
                i,
                k.sum(),
                round(offset, 3),
                np.round([np.std(d), np.sum(((d - offset) / err[k]) ** 2)], 2),
            )


from scipy.optimize import least_squares

from transits import CENTERS

VALID = np.array([0, 1, 2, 3, 5, 6, 7, 8, 9])
PUBLISHED = np.array([3744.4534, 3836.9195, 3932.7322])
# Symmetrized marginal scales in Table 2. These are regularization scales,
# not an independent prior. Reintroduce cross-terms via the data derivatives.
SCALE = np.array(
    [
        [
            0.0076,
            0.0007,
            3.5e-6,
            1e-5,
            0.043,
            0.0038,
            0.0016,
            0.0097,
            0.013,
            0.21,
            0.034,
            0.012,
            0.0077,
            0.0059,
            0.64,
            3.8,
            6.2,
            4.1,
            0.04,
            0.038,
            0.0083,
        ],
        [
            0.0072,
            0.00073,
            6e-6,
            1.1e-5,
            0.046,
            0.0042,
            0.0017,
            0.0059,
            0.0135,
            0.19,
            0.036,
            0.0074,
            0.004,
            0.0067,
            0.49,
            6.75,
            5.7,
            4.75,
            0.103,
            0.07,
            0.01,
        ],
        [
            0.0096,
            0.00093,
            5.2e-6,
            3e-5,
            0.045,
            0.0096,
            0.0025,
            0.0093,
            0.013,
            0.265,
            0.036,
            0.0105,
            0.0059,
            0.0078,
            0.54,
            5.4,
            6.6,
            5.9,
            0.038,
            0.075,
            0.018,
        ],
    ]
)


def ph_errors(fits, i):
    f = fits["sap"]
    peak = max(abs(g["mid"] - f["mid"]) * 1440 for g in fits.values() if g and g["hit"])
    width = max(abs(g["h"] - f["h"]) for g in fits.values() if g and g["hit"])
    return (
        max(peak, f["err"] * (2 if i == 0 else 1.4), 15 if i == 0 else 8.4),
        max(width, f["dh"] * 1.71, 0.41 if i == 0 else 0.36),
    )


def whiten(diagonal, group, floor):
    cov = np.diag(np.array(diagonal) ** 2) + np.equal.outer(group, group) * floor**2
    return np.linalg.inv(np.linalg.cholesky(cov))


def problem(j, n=9, wide=1.0, jitter=4.0, outer=True, step=0.15):
    phot, e, (inst, time, vel, err) = data()
    idx = VALID[:n]
    end = CENTERS[idx[-1]] + 1
    if n==13:
        from score import load
        test=load("test.json.gz")
        idx=np.r_[VALID,10:14]
        end=4050.
        for s in ("89","93","96","98"):
            phot.append(test[s]["fits"])
            e=np.vstack([e,*[r[1:3] for r in test[s]["eclipses"] if r[0]=="A"]])
    e = e[e[:, 0] < end]
    keep = (inst == 0) if j == 2 else (inst != 0) if j == 1 else np.ones(len(inst), bool)
    # The historical last-season check includes all older RVs (last BTJD 2688).
    inst, time, vel, err = [x[keep] for x in (inst, time, vel, err)]
    rvw = whiten(err, np.floor(time + 0.25), jitter)
    labels = np.unique(inst)
    offsets = np.linalg.qr(rvw @ (inst[:, None] == labels))[0]
    yr = np.array([0] * 3 + [1] * 3 + [2] * 3+[3]*4)[:n]
    tm, dh = np.array([ph_errors(f, i) for f, i in zip(phot, idx)]).T
    timew = whiten(tm, yr, 4)
    widthw = whiten(dh, yr, 0.15)
    eclipsew = whiten(np.full(len(e), 0.65), np.digitize(e[:, 0], [1800, 2800,3500]), 0.35)
    ym = np.array([f["sap"]["mid"] for f in phot[:n]])
    yh = np.array([f["sap"]["h"] for f in phot[:n]])
    center = FAMILIES[j].copy()
    if not outer:
        center[20] = 0
    scales = SCALE[j]
    live = np.arange(21 if outer else 14)

    # The comparison with zero outer mass uses photometry alone.
    def params(x):
        a = center.copy()
        a[live] += x * scales[live]
        return a

    def predict(x, prec=step):
        a = params(x)
        return observable(a, RADII[j], time, e[:, 0], step=prec,extend=n==13)

    def blocks(x):
        tc, dur, rv, es = predict(x)
        u = rvw @ (vel - rv)
        return [
            timew @ ((tc[idx] - ym) * 1440),
            widthw @ (dur[idx] - yh),
            eclipsew @ (es - e[:, 1]),
            (u - offsets @ (offsets.T @ u)) if outer else np.empty(0),
            x / wide,
        ]

    def residual(x):
        return np.concatenate(blocks(x))

    # Numerical derivatives use common times, integration steps and parameter
    # scales. The forward stencil is checked against forecast perturbations.
    def jac(x):
        y = residual(x)
        return np.array([(residual(x + h) - y) / 0.0005 for h in np.eye(len(x)) * 0.0005]).T

    low = np.full(len(live), -6.0)
    low[13] = -center[13] / scales[13]
    high = np.full(len(low), 6.0)
    if not outer:
        low[[7, 9, 10, 11, 12]] = -30
        high[[7, 9, 10, 11, 12]] = 30
    return predict, blocks, residual, jac, params, (low, high)


def solve(j, n=9, wide=1.0, jitter=4.0, outer=True):
    predict, blocks, residual, jac, params, bounds = problem(j, n, wide, jitter, outer)
    fit = least_squares(
        residual,
        np.zeros(len(bounds[0])),
        jac=jac,
        bounds=bounds,
        ftol=1e-6,
        xtol=1e-5,
        max_nfev=35,
    )
    x = fit.x
    tc, dur, _, _ = predict(x, 0.11)
    sigma = np.linalg.inv(fit.jac.T @ fit.jac)
    dest = np.arange(10, 13) if n == 9 else VALID[6:9]
    pred0 = predict(x)[0][dest]
    J = np.array(
        [(predict(x + h)[0][dest] - pred0) * 1440 / 0.001 for h in np.eye(len(x)) * 0.001]
    ).T
    cov = J @ sigma @ J.T
    cost = [float(y @ y) for y in blocks(x)]
    d = {
        "family": NAMES[j],
        "train": n,
        "wide": wide,
        "jitter": jitter,
        "outer": outer,
        "steps": fit.nfev,
        "ok": bool(fit.success),
        "params": params(x).tolist(),
        "x": x.tolist(),
        "cov": sigma.tolist(),
        "chi": cost,
        "t": tc.tolist(),
        "h": dur.tolist(),
        "predcov": cov.tolist(),
    }
    base = PUBLISHED if n == 9 else np.array([r["sap"]["mid"] for r in data()[0][-3:]])
    print(
        j,
        n,
        wide,
        jitter,
        outer,
        fit.nfev,
        fit.success,
        "cost",
        np.round(cost, 1),
        "mass",
        round(params(x)[13] * 317.83, 1),
        "forecast",
        np.round((tc[dest] - base) * 1440, 1),
        "+-",
        np.round(np.sqrt(cov.diagonal()), 1),
        flush=True,
    )
    return d


if __name__ == "__main__":
    z = []
    for n, w, jit in [(6, 1.0, 4.0), (9, 1.0, 4.0), (9, 3.0, 4.0), (9, 1.0, 0.0)]:
        for j in [0, 1, 2]:
            z.append(solve(j, n, w, jit))
            Path("../../data/cache/toi/forecasts.json").write_text(json.dumps(z, allow_nan=False))


def bootstrap(row, logn=5):
    """Nonlinear stress test. Perturb all whitened constraints, including
    regularizers, then refit. The small net estimates scale, not tail odds.
    """
    from scipy.special import ndtri
    from scipy.stats import qmc

    j = NAMES.index(row["family"])
    pred, _blocks, res, jac, params, bounds = problem(j, wide=row["wide"], step=0.2)
    x = np.array(row["x"])
    targets = ndtri(qmc.Sobol(len(res(x)), seed=6007 + j).random_base2(logn))
    out = []
    for target in targets:
        # Work on the observed residuals so the center is the real fitted system.
        fit = least_squares(
            lambda z, target=target: res(z) - target,
            x,
            jac=jac,
            bounds=bounds,
            ftol=2e-5,
            xtol=5e-5,
            max_nfev=24,
        )
        t = pred(fit.x, 0.11)[0][-3:]
        out.append(
            [*((t - PUBLISHED) * 1440), params(fit.x)[13] * 317.83, int(fit.success), fit.nfev]
        )
    a = np.array(out)
    print(
        row["family"],
        row["wide"],
        int(a[:, 4].sum()),
        np.round(a[:, :3].mean(axis=0), 1),
        np.round(np.std(a[:, :3], axis=0), 1),
        "interval",
        np.round(np.percentile(a[:, 1] - a[:, 0], [16, 50, 84]), 1),
        flush=True,
    )
    return out


def stress():
    p = Path("../../data/cache/toi")
    rows = json.loads((p / "forecasts.json").read_text())
    out = []
    for r in rows[3:9]:
        out.append(bootstrap(r))
        (p / "bootstrap.json").write_text(json.dumps(out, allow_nan=False))
    rivals = [solve(j, 9, 20.0, 4.0, False) for j in range(3)]
    (p / "rivals.json").write_text(json.dumps(rivals, allow_nan=False))


def retry(ref):
    """Extend every iteration-limited perturbation without altering the freeze."""
    from scipy.special import ndtri
    from scipy.stats import qmc

    refined = []
    for row, draws in zip(ref["fits"][3:9], ref["refits"]):
        j = NAMES.index(row["family"])
        pred, _, res, jac, params, bounds = problem(j, wide=row["wide"], step=0.2)
        x = np.array(row["x"])
        targets = ndtri(qmc.Sobol(len(res(x)), seed=6007 + j).random_base2(5))
        out = []
        for i, d in enumerate(draws):
            if d[4]:
                out.append(d)
                continue
            fit = least_squares(
                lambda z, target=targets[i], res=res: res(z) - target,
                x,
                jac=jac,
                bounds=bounds,
                ftol=2e-5,
                xtol=5e-5,
                max_nfev=90,
            )
            t = pred(fit.x, 0.11)[0][-3:]
            out.append(
                [
                    *((t - PUBLISHED) * 1440),
                    params(fit.x)[13] * 317.83,
                    int(fit.success),
                    fit.nfev,
                ]
            )
            print(j, i, fit.success, fit.nfev, flush=True)
        refined.append(out)
        Path("../../data/cache/toi/retried.json").write_text(json.dumps(refined, allow_nan=False))

FUTURE=np.array([4403.1374,4495.8436,4591.6908,4684.1435])
def update(j,wide,outer=True):
    """Retrospective ephemeris update. Never used in the external test."""
    pr,blocks,res,jac,par,bounds=problem(j,13,wide,4.,outer)
    fit=least_squares(res,np.zeros(len(bounds[0])),jac=jac,bounds=bounds,
            ftol=2e-6,xtol=1e-5,max_nfev=60)
    x=fit.x
    a=par(x)
    cov=np.linalg.inv(fit.jac.T@fit.jac)
    # Recenter the integrations on the closest approaches before differentiating.
    t=refine(fast(a,.11),a,FUTURE,RADII[j])[:,0]
    def f(z):
        p=par(z)
        return events(fast(p,.12)(t),init(p)[1],RADII[j])[:,0]*1440
    J=np.array([(f(x+h)-f(x-h))/.002 for h in np.eye(len(x))*.001]).T
    err=np.sqrt((J@cov@J.T).diagonal())
    cost=[v@v for v in blocks(x)]
    print(j,wide,outer,fit.success,"mass",round(a[13]*317.83,2),"cost",np.round(cost,2),"minutes",np.round((t-FUTURE)*1440,1),np.round(err,1),flush=True)
    return dict(j=j,wide=wide,outer=outer,ok=bool(fit.success),params=a.tolist(),cost=cost,
                centers=t.tolist(),err=err.tolist(),merr=np.sqrt(cov[13,13])*SCALE[j][13]*317.83)


def future():
    out=[]
    for w in [1.,3.,20.]:
        for j in range(3):
            out.append(update(j,w,w!=20.))
            Path("../../data/cache/toi/updated.json").write_text(json.dumps(out,allow_nan=False))
