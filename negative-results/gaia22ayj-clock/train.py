"""Estimate competing ZTF clocks with exposure integration. No Gaia input."""

import json
import sys

import numpy as np
from model import BASE, HERE, RATES, Fit, clock, mesh
from scipy.ndimage import minimum_filter


def modes(fit, daily=0):
    x, q = mesh()
    if daily:
        center = 86400 / (86400 / BASE + daily) - BASE
        x = center * 1000 + x
    chi = fit.grid(x, q)[:, :, 0]
    out = {}
    for key, rate in RATES.items():
        use = np.arange(len(q)) if rate is None else np.where(q == rate)[0]
        z = chi[:, use]
        loc = np.where(z == minimum_filter(z, size=(7, 5)))
        ranked = []
        for i in np.argsort(z[loc])[:8]:
            a, b = loc[0][i], loc[1][i]
            v = fit.refine(x[a], q[use[b]], rate is None)
            if all(abs(v[0] - w[0]) > 0.005 or abs(v[1] - w[1]) > 0.1 for w in ranked):
                ranked.append(v)
        out[key] = sorted(ranked, key=lambda m: m[2])[:4]
    return out


def local(s, ref):
    return {key: s.refine(x, q, key == "free") for key, (x, q, _) in ref.items()}


def uncertainty(fit, key, best, dropped):
    x, q, chi = best
    y, coef = fit.model(x, q)
    dof = len(y) - coef.size - 1 - int(key == "free")
    deriv = []
    for dx, dq in ((0.0003, 0), (0, 0.006)):
        hi = fit.model(x + dx, q + dq)[0]
        lo = fit.model(x - dx, q - dq)[0]
        deriv.append((hi - lo) / (2 * (dx + dq) * fit.s))
    J = np.asarray(deriv)
    I = J @ J.T
    # Conditional period uncertainty at a fixed rate. For the literature clock
    # include rate uncertainty along the fitted period/rate degeneracy.
    scale = max(1, chi / dof)
    if key == "free":
        formal = np.linalg.inv(I) * scale
    else:
        formal = np.diag([scale / I[0, 0], 0.0])
        if key == "reported":
            v = np.array([-I[0, 1] / I[0, 0], 1.0])
            formal += np.outer(v, v) * 0.12**2
    a = np.array([m[key][:2] for m in dropped.values()])
    jk = np.cov(a.T, ddof=0) * (len(a) - 1)
    # Conservative forecast: add the season variance even though the jackknife
    # also contains measurement noise. Finite-sample diagnostic, not formal CI.
    total = formal + jk
    return {
        "dof": dof,
        "coef": coef.tolist(),
        "rms": np.std(y - fit.y),
        "formal": formal.tolist(),
        "season": jk.tolist(),
        "cov": total.tolist(),
    }


def conditional_null(fit, ref, n=2000):
    """Known-frequency coherence only, one phase shift per observing night."""
    from model import basis

    rng = np.random.default_rng(996)
    nights = np.unique(fit.d.night, return_inverse=True)[1]
    result = {}
    for key in ("steady", "reported"):
        x, q, obs = ref[key]
        counts = 0
        for _ in range(n // 50):
            phi = clock(fit.t, x, q) + rng.random((50, max(nights) + 1))[:, nights]
            a = basis(phi, fit.dt, BASE + x * 0.001) / fit.s[None, :, None]
            w = fit.y / fit.s
            chi = np.full(50, w @ w)
            for ix in fit.groups:
                f = np.linalg.qr(a[:, ix, :])[0]
                chi -= ((f.transpose(0, 2, 1) @ w[ix]) ** 2).sum(axis=1)
            counts += int((chi <= obs).sum())
        result[key] = counts
    return result


def train(d, wide=False):
    good = d.loc[~d.event]
    fit = Fit(good)
    grid = modes(fit)
    ref = {key: v[0] for key, v in grid.items()}
    drops = {}
    for j in sorted(good.season.unique()):
        m = Fit(good[good.season != j])
        drops[str(j)] = local(m, ref)
    info = {key: uncertainty(fit, key, row, drops) for key, row in ref.items()}
    mnight = good.night.value_counts().idxmax()
    variations = {
        "include_event": Fit(d),
        "h3": Fit(good, h=3),
        "h4": Fit(good, h=4),
        "one_wave": Fit(good, h=1),
        "common": Fit(
            good.assign(mag=good.mag - good.groupby("oid").mag.transform("median"), allband=1),
            group="allband",
        ),
        "floor30": Fit(good, floor=0.30),
        "flux": Fit(good, flux=True),
        "drop_dense_night": Fit(good[good.night != mnight]),
        "deep": Fit(good[good.limitmag > 20.4]),
        "clean_position": Fit(good[good.sep < 0.5]),
        "g": Fit(good[good.filtercode == "zg"]),
        "r": Fit(good[good.filtercode == "zr"]),
    }
    sens = {key: dict(n=len(m.d), **local(m, ref)) for key, m in variations.items()}
    out = {
        "grid": grid,
        "uncertainty": info,
        "deleted": drops,
        "sensitivity": sens,
        "night_null": conditional_null(fit, ref),
        "dense_night": int(mnight),
    }
    if wide:
        out["aliases"] = {str(a): modes(fit, a)["free"][0] for a in [-1, -0.5, 0.5, 1]}
    return out


def show(o):
    for k, v in o["grid"].items():
        u = o["uncertainty"][k]
        print(k, np.round(v[0], 6), "sigma", np.sqrt(np.diag(u["cov"])), "rms", u["rms"])
    for k, v in {**o["deleted"], **o["sensitivity"]}.items():
        print(
            k,
            v.get("n", ""),
            np.round(v["free"], 4),
            "fixed gain",
            round(v["steady"][2] - v["reported"][2], 2),
        )
    print("null", o["night_null"], "aliases", o.get("aliases"))


if __name__ == "__main__":
    from calibrate import photometry
    from model import setup
    from obtain import TARGET

    d = setup(photometry(*next(iter(TARGET.items()))))
    out = train(d, "--wide" in sys.argv)
    show(out)
    if "--freeze" in sys.argv:
        assert "--wide" in sys.argv
        with (HERE / "forecast.json").open("x") as f:
            json.dump(out, f, indent=1, allow_nan=False)
            f.write("\n")
