"""Check recurrence, off-phase loss, the VSX ephemeris and longer-period rivals."""

import numpy as np
import pandas as pd
from cutouts import SECTORS
from scipy.optimize import minimize_scalar
from timing import CACHE, DAY, phase, prediction
from validation import FORECAST


def load_data(short=True):
    return {s: dict(np.load(CACHE / f"series{s}.npz")) for s in (SECTORS[:4] if short else SECTORS)}


def project(a, x):
    xx = x.copy()
    for i in np.unique(a["day"]):
        ix = a["day"] == i
        q = a["basis"][ix]
        xx[ix] -= q @ (q.T @ xx[ix])
    return xx


def wave(a, m, shift=0.0):
    return project(a, prediction(a["t"] - shift, float(a["exp"]), m))


def coefficient(a, model):
    xx, yy = model / a["e"], a["y"] / a["e"]
    return np.array([xx @ yy, xx @ xx])


def score(v, m, shift=0.0):
    num, den = np.sum([coefficient(a, wave(a, m, shift)) for a in v.values()], axis=0)
    return num / den, num / np.sqrt(den)


def shift_fit(v, m=FORECAST):
    def cost(delta):
        return -score(v, m, delta)[1]

    f = minimize_scalar(cost, method="bounded", bounds=(-110, 110))
    return f.x, -f.fun


def aliases(v, m=FORECAST):
    # The older period gets a free epoch rather than assuming which
    # timescale the catalogue used or which light minimum it reported.
    vsx = dict(m, period=0.0289 * DAY)
    rows = []
    for name, trial in [("orbital", m), ("VSX", vsx), ("half", dict(m, period=m["period"] / 2))]:
        for f in np.arange(120) / 120:
            beta, z = score(v, trial, f * trial["period"])
            rows.append(dict(clock=name, phase=f, beta=beta, z=z))
    other = pd.DataFrame(rows)
    other.to_csv(CACHE / "offsets.csv", index=False)
    print(other.loc[other.groupby("clock").z.idxmax()].round(3).to_string(index=False))
    q = other.query("clock=='orbital' and phase>.12 and phase<.88").z
    print("off-phase median, scale, max", np.round([q.median(), q.std(), q.max()], 3))
    for s, b in v.items():
        assert np.max(abs(wave(b, m) - b["X"])) < 1.0e-10
        fit = shift_fit({s: b})
        print(s, "best shift, z", np.round(fit, 2), flush=True)
    print("combined shift", np.round(shift_fit(v), 3))
    j = [shift_fit({k: b for k, b in v.items() if k != s})[0] for s in v]
    print("sector jackknife error", round(np.std(j) * np.sqrt(len(j) - 1), 2))
    # At twice the period fit even and odd conjunctions independently.
    normal, rhs = np.zeros((2, 2)), np.zeros(2)
    alt = dict(m, period=2 * m["period"])
    for a in v.values():
        design = np.stack([wave(a, alt), wave(a, alt, m["period"])], 1) / a["e"][:, None]
        normal += design.T @ design
        rhs += design.T @ (a["y"] / a["e"])
    cov = np.linalg.inv(normal)
    print(
        "even odd amplitude & formal error",
        np.round(cov @ rhs, 3),
        np.round(np.sqrt(np.diag(cov)), 3),
    )
    print("halfway between predicted eclipses", np.round(score(v, m, 0.5 * m["period"]), 3))


def smooth(v, m=FORECAST):
    # Post-hoc test prompted by the two humps visible in the folded
    # residuals. Fit one common eclipse plus variable low harmonics.
    for hmax in [1, 2, 3]:
        normals, scores, labels = [], [], []
        for s, a in v.items():
            arg = 2 * np.pi * phase(a["t"], m) / m["period"]
            smooth = np.stack(
                [
                    func(h * arg) * np.sinc(h * a["exp"] / m["period"])
                    for h in range(1, hmax + 1)
                    for func in (np.cos, np.sin)
                ],
                1,
            )
            mat = np.c_[a["X"], project(a, smooth)] / a["e"][:, None]
            y = a["y"] / a["e"]
            for d in np.unique(a["day"]):
                idx = a["day"] == d
                normals.append(mat[idx].T @ mat[idx])
                scores.append(mat[idx].T @ y[idx])
                labels.append(s)
        N = np.sum(normals, 0)
        b = np.sum(scores, 0)
        beta = np.linalg.solve(N, b)
        formal = np.sqrt(np.diag(np.linalg.inv(N)))
        ses = [formal]
        for key in [np.arange(len(labels)), np.array(labels)]:
            parts = []
            for k in np.unique(key):
                A = N - np.sum(np.array(normals)[key == k], 0)
                u = b - np.sum(np.array(scores)[key == k], 0)
                parts.append(np.linalg.solve(A, u))
            ses.append(np.std(parts, axis=0) * np.sqrt(len(parts) - 1))
        err = np.max(ses, 0)
        print("harmonics", hmax, "beta", beta.round(4), "errors", err.round(4))
        if hmax == 3:
            a = pd.DataFrame(dict(value=beta, err=err, formal=formal, day=ses[1], sector=ses[2]))
            a.to_csv(CACHE / "harmonics.csv", index=False)


def forecast_error():
    from timing import edges, gaia

    times, errors, _, _ = edges(gaia())
    m = FORECAST
    n = np.array(m["n"])
    ne = int(np.rint((times[4] - times[0]) / m["period"]))
    X = np.c_[np.ones(4), n]
    sig2 = errors**2 + 4
    cov = np.linalg.inv(X.T @ (X / sig2[:4, None]))

    def sigma(k):
        x = np.array([0.5, k - 0.5 * ne])
        return np.sqrt(x @ cov @ x + sig2[4] / 4)

    print("epoch error", sigma(0), "final Gaia", sigma(ne))
    v = load_data()
    sens = []
    for s, a in v.items():
        c = a["X"] / a["e"]
        u = (wave(a, m, 1) - wave(a, m, -1)) / (2 * a["e"])
        L = u - c * (u @ c) / (c @ c)
        amp = (a["y"] / a["e"]) @ c / (c @ c)
        sens.append(np.sum((amp * L) ** 2))
        k = (np.mean(a["t"]) - m["t0"]) / m["period"]
        print(s, "formal and forecast", 1 / np.sqrt(sens[-1]), sigma(k))
    print("combined formal", 1 / np.sqrt(sum(sens)))


if __name__ == "__main__":
    v = load_data()
    aliases(v)
    smooth(v)
    forecast_error()
