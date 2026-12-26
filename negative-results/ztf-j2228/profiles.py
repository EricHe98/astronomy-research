"""Post-prediction refits. Do the other clocks work if allowed to move?"""

import numpy as np
import pandas as pd
from archive import J, gaia, ground, panstarrs
from clock import MID, SPAN, F, flux
from predict import prepare, visits
from scipy.optimize import minimize

P0 = 86400 / F
UNIT = -2 * (P0 / (SPAN * 86400)) ** 2 * 1e12


def observations(strict=True):
    z = ground()
    if strict:
        z = z[z.clean]
    yr, y, w = flux(z[["time", "mag", "magerr", "code", "sid"]].to_numpy(float).T)
    nights = np.unique(np.floor(z.time - 0.8), return_inverse=True)[1]
    w /= np.sqrt(np.maximum(1.0, np.bincount(nights)[nights] / 10.0))
    base = np.unique(np.column_stack([yr, z.sid]), axis=0, return_inverse=True)[1]
    a = pd.DataFrame(dict(time=z.time, band=z.code, err=1 / w, y=y, base=base, exp=z.exptime))
    g = visits(gaia(), strict)
    yr = np.floor((g["mid"] + 150) / 365.25)
    # Approximate a whole Gaia visit by a uniform exposure of the same
    # second moment. The sealed predictions still integrate individual CCDs.
    var = np.sum(g["w"] * ((g["t"] - g["mid"][:, None]) * 86400) ** 2, axis=1)
    b = pd.DataFrame(
        dict(
            time=g["mid"],
            band=3,
            err=2.5 * g["err"],
            y=g["y"],
            base=200 + yr,
            exp=np.sqrt(12 * var + 4.42**2),
        )
    )
    p = prepare(panstarrs(), strict)
    c = pd.DataFrame(
        dict(time=p.mid, band=4, err=p.err * 1.65, y=p.y, base=300 + p.filterID, exp=p.expTime)
    )
    d = pd.concat([a, b, c], ignore_index=True)
    d["year"] = np.floor((d.time + 150) / 365.25).astype(int)
    return d


class Fit:
    """Profile out per-group zero points and free Fourier coefficients."""

    def __init__(self, d, mode="pooled", h=(1, 2, 3, 4)):
        self.dat = d
        self.h = np.asarray(h)
        self.n = len(d)
        self.dt = d.time.to_numpy() - MID
        self.x = self.dt / SPAN
        self.b = (self.dt * F) % 1.0
        self.w = 1 / d.err.to_numpy()
        self.zero = np.unique(d.base, return_inverse=True)[1]
        self.den = np.bincount(self.zero, weights=self.w**2)
        self.y = self.subtract(d.y.to_numpy()) * self.w
        self.sinc = np.sinc(d.exp.to_numpy()[:, None] * F / 86400 * self.h)
        if mode == "pooled":
            self.groups = [np.ones(len(d), bool)]
        elif mode == "separate":
            self.groups = [d.band.to_numpy() == k for k in np.unique(d.band)]
        elif mode == "surveys":
            bands = np.maximum(d.band.to_numpy(), 2)
            self.groups = [bands == k for k in np.unique(bands)]
        else:
            raise ValueError(mode)

    def subtract(self, v):
        avg = np.bincount(self.zero, weights=self.w**2 * v) / self.den
        return v - avg[self.zero]

    def model(self, pars, kind, detail=False):
        x = self.x
        if kind == "linear":
            extra = [x]
        elif kind == "quadratic":
            extra = [x, x * x]
        elif kind == "cubic":
            extra = [x, x * x, x * x * x]
        elif kind == "break":
            extra = [x, np.maximum(x - pars[2], 0.0)]
        elif kind == "jump":
            extra = [x, (x > self.cut).astype(float)]
        else:
            raise ValueError(kind)
        phase = self.b + sum(c * v for c, v in zip(pars, extra))
        if kind == "break":
            extra.append(-pars[1] * (x > pars[2]))
        angle = 2 * np.pi * phase[:, None] * self.h
        cc = self.sinc * np.cos(angle)
        ss = self.sinc * np.sin(angle)
        raw = np.column_stack([cc, ss])
        deriv = np.column_stack([-ss * self.h, cc * self.h]) * 2 * np.pi
        design = np.column_stack([self.subtract(s) for s in raw.T]) * self.w[:, None]
        slope = np.empty(len(x))
        coefs = []
        resid = self.y.copy()
        for use in self.groups:
            m = design[use]
            coef = np.linalg.solve(m.T @ m, m.T @ self.y[use])
            coefs.append(coef)
            resid[use] -= m @ coef
            slope[use] = deriv[use] @ coef
        loss = resid @ resid
        if detail:
            return loss, coefs, resid, phase, slope
        grad = [-2 * (resid * self.w * slope) @ v for v in extra]
        return loss, np.array(grad)

    def solve(self, kind, start=None):
        bounds = [(-0.9, 0.9)]
        if kind != "linear":
            bounds.append((-0.85, 0.85))
        if kind == "break":
            bounds.append((self.x.min() + 0.08, self.x.max() - 0.08))
        if kind == "cubic":
            bounds.append((-0.65, 0.65))
        seeds = {
            "linear": [[0.0], [0.12], [-0.12], [0.25], [-0.25]],
            "quadratic": [[0.0, -0.18], [0.0, 0.0], [0.0, 0.15], [0.0, -0.5]],
            "cubic": [[-0.01, -0.18, 0.0]],
            "break": [[-0.36 * c + 0.12, -0.24, c] for c in np.linspace(-0.9, 0.2, 9)],
            "jump": [[0.0, 0.0], [0.1, -0.09], [-0.1, 0.09]],
        }
        if start is not None:
            seeds[kind] = [start]
        trials = [
            minimize(self.model, s, args=(kind,), jac=True, method="L-BFGS-B", bounds=bounds)
            for s in seeds[kind]
        ]
        r = min(trials, key=lambda y: y.fun)
        if not r.success and np.max(abs(r.jac)) > 0.015:
            raise RuntimeError(r)
        return r


def period(k):
    return 86400 / (F + k / SPAN)


def checks(d, label, mode="pooled", h=(1, 2, 3, 4)):
    obj = Fit(d, mode, h)
    quad = obj.solve("quadratic")
    lin = obj.solve("linear")
    years = np.unique(d.year)
    p = np.array([Fit(d[d.year != yr], mode, h).solve("quadratic", quad.x).x for yr in years])
    sd = np.std(p, axis=0) * np.sqrt(len(p) - 1)
    dt = 0.00001
    hess = np.stack(
        [
            (obj.model(quad.x + step, "quadratic")[1] - obj.model(quad.x - step, "quadratic")[1])
            / (2 * dt)
            for step in np.eye(2) * dt
        ]
    )
    se = np.sqrt(np.diag(2 * np.linalg.inv(hess)))
    return dict(
        name=label,
        n=len(d),
        years=len(years),
        df=quad.x[0],
        q=quad.x[1],
        loss=quad.fun,
        linear=lin.fun - quad.fun,
        period=period(quad.x[0]),
        rate=UNIT * quad.x[1],
        formal=-UNIT * se[1],
        year_error=-UNIT * sd[1],
        smaller=UNIT * p[:, 1].max(),
        larger=UNIT * p[:, 1].min(),
        p_error=sd[0] * P0**2 / (SPAN * 86400),
    )


def alternatives(d):
    obj = Fit(d)
    fits = []
    for kind in ("linear", "quadratic", "cubic", "break", "jump"):
        if kind == "jump":
            trials = []
            for year in np.unique(d.year)[:-1]:
                obj.cut = (obj.x[d.year <= year].max() + obj.x[d.year > year].min()) * 0.5
                trials.append((obj.solve(kind), obj.cut))
            z, cut = min(trials, key=lambda pair: pair[0].fun)
        else:
            z = obj.solve(kind)
            cut = z.x[2] if kind == "break" else np.nan
        fits.append(
            dict(
                model=kind,
                loss=z.fun,
                df=z.x[0],
                curvature=z.x[1] if kind in ("quadratic", "cubic") else np.nan,
                cubic=z.x[2] if kind == "cubic" else np.nan,
                cut=MID + 59000 + SPAN * cut,
                change=z.x[1] if kind in ("jump", "break") else np.nan,
            )
        )
    return pd.DataFrame(fits)


def run():
    d = observations()
    full = checks(d, "shared")
    z = d[d.band < 3]
    rows = [
        full,
        checks(d, "free surveys", "surveys"),
        checks(d, "free bands", "separate"),
        checks(observations(False), "inclusive"),
        checks(z, "ZTF"),
        checks(z, "ZTF g/r", "separate"),
        checks(d[d.band != 4], "omit PS1"),
        checks(d[d.band != 3], "omit Gaia"),
        checks(d[d.band != 1], "omit green"),
        checks(d[d.band != 2], "omit red"),
    ]
    meta = ground()
    for label, cut in [
        ("ZTF depth>20.1", meta.limitmag > 20.1),
        ("ZTF field 770", meta.field == 770),
        ("ZTF field 771", meta.field == 771),
    ]:
        rows.append(checks(z[z.time.isin(meta.loc[cut, "time"])], label))
    for h in [(1,), (2,), (3,), (4,), (1, 3), (2, 4), (1, 2, 3, 4, 5, 6)]:
        rows.append(checks(d, "h" + "".join(map(str, h)), h=h))
    frame = pd.DataFrame(rows)
    alt = alternatives(d)
    print(frame.round(6).to_string(index=False), flush=True)
    print(alt.round(6).to_string(index=False), flush=True)
    frame.to_csv(J / "profiles.csv", index=False, float_format="%.9f")
    alt.to_csv(J / "models.csv", index=False, float_format="%.9f")


if __name__ == "__main__":
    run()
