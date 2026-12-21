"""Conditional prediction scores for two held-out surveys, given the ZTF fit.

Integrate out the amplitude analytically and propagate joint uncertainty
in timing and waveform. The weights refer to these specific forecasts.
They cannot identify a physical cause with the same photometric signature.
"""

import numpy as np
import pandas as pd
from archive import J, gaia, panstarrs
from clock import MID, SPAN, F, adjustment, lock
from predict import prepare, visits
from scipy.special import log_ndtr, logsumexp, softmax

MODELS = ["smooth", "constant", "break", "jump", "wander", "half", "flat", "smooth+noise"]
NOMINAL = np.ones(len(MODELS)) / len(MODELS)
SKEPTICAL = np.array([0.005, 0.20, 0.15, 0.09, 0.40, 0.10, 0.05, 0.005])
DRAWS = 65536


def sample():
    early = visits(gaia(), True)
    cut = early["mid"] < lock()["all_linear"]["start"]
    t = early["mid"][cut]
    # Give Gaia a new baseline for each season to absorb long-term changes.
    ga = dict(
        t=t,
        y=early["y"][cut],
        e=early["err"][cut] * 2.1,
        zero=np.floor((t + 150) / 365.25),
        group=np.cumsum(np.r_[1, np.diff(t) > 1]),
    )
    delta = (early["t"][cut] - t[:, None]) * F
    h = np.arange(1, 5)
    ga["kernel"] = np.sinc(h * F * 4.42 / 86400) * np.sum(
        early["w"][cut, :, None] * np.exp(2j * np.pi * delta[:, :, None] * h), axis=1
    )
    x = prepare(panstarrs(), True)
    trial = pd.read_csv(J / "prediction.csv")
    measured = trial[(trial.archive == "PS1") & (trial.qa == "strict")].noise.item()
    print("Error inflation from corrected Pan-STARRS residuals", measured, flush=True)
    ps = dict(
        t=x.mid.to_numpy(),
        y=x.y.to_numpy(),
        e=x.err.to_numpy() * measured,
        zero=x.filterID.to_numpy(),
        group=x.night.to_numpy(),
        kernel=np.sinc(x.expTime.to_numpy()[:, None] * F / 86400 * h),
    )
    return ga, ps


def precision(d):
    # Shared 3% fluctuation per visit group, on top of empirical scatter.
    cov = np.diag(d["e"] ** 2) + 0.03**2 * np.equal.outer(d["group"], d["group"])
    w = np.linalg.inv(cov)
    z = np.equal.outer(d["zero"], np.unique(d["zero"])).astype(float)
    return w - w @ z @ np.linalg.solve(z.T @ w @ z, z.T @ w)


def evidence(d, w, model):
    # Gaussian scale N(1,0.45^2), restricted to positive values. All
    # ratios use the flat forecast with the same covariance as reference.
    prior = 0.45**-2
    a = np.sum((model @ w) * model, axis=1) + prior
    b = model @ (w @ d["y"]) + prior
    return (
        0.5 * (np.log(prior / a) + b * b / a - prior)
        + log_ndtr(b / np.sqrt(a))
        - log_ndtr(np.sqrt(prior))
    )


def parameters(z, rng, n):
    def vec(m):
        return [m["df"], m["q"], *m["coef"]]

    a = np.array(list(map(vec, z["jack"])))
    jac = (a - a.mean(0)) * np.sqrt(1 - 1 / len(a))
    return np.array(vec(z)) + rng.normal(size=(n, len(a))) @ jac


def simulation(mode, z, data, n, rng):
    t = np.concatenate([d["t"] for d in data])
    x = (t - MID) / SPAN
    kernels = np.vstack([d["kernel"] for d in data])
    h = np.arange(1, 5)
    pars = parameters(z, rng, n)
    base = ((t - MID) * F) % 1
    phase = base + pars[:, 0, None] * x + pars[:, 1, None] * adjustment(x, z["which"], z["cut"])
    # One uncertain, common zero point per telescope, 8.6 s typical.
    idx = np.repeat([0, 1], [len(d["t"]) for d in data])
    phase += rng.normal(0, 0.005, (n, 2))[:, idx]
    if mode in ("wander", "smooth+noise"):
        # Extrapolate with phase noise around either of the two ephemerides.
        # Shared path across both archives, in cycles per sqrt(year).
        order = np.argsort(-t)
        dt = -np.diff(np.r_[z["start"], t[order]]) / 365.25
        assert min(dt) >= 0
        noise = rng.normal(size=(n, len(t))) * np.sqrt(dt)
        scale = rng.choice([0.02, 0.06, 0.15], size=(n, 1))
        phase[:, order] += scale * np.cumsum(noise, axis=1)
    c = pars[:, 2:6] - 1j * pars[:, 6:]
    if mode == "half":
        c[:, ::2] = 0.0
    return (kernels * c[:, None, :] * np.exp(2j * np.pi * phase[:, :, None] * h)).real.sum(axis=2)


def run():
    data = sample()
    w = [precision(d) for d in data]
    forecasts = lock()
    scores = []
    for i, mode in enumerate(MODELS):
        rng = np.random.default_rng(250061 + i)
        z = forecasts[
            "clean_"
            + {
                "wander": "linear",
                "constant": "linear",
                "smooth": "quadratic",
                "half": "quadratic",
                "smooth+noise": "quadratic",
                "flat": "linear",
            }.get(mode, mode)
        ]
        batches = []
        n = DRAWS * 8 if mode == "wander" else DRAWS
        for _ in range(n // 256):
            if mode == "flat":
                batches.append(np.zeros((256, 2)))
                continue
            u = simulation(mode, z, data, 256, rng)
            ga, ps = np.split(u, [len(data[0]["t"])], axis=1)
            scoreset = []
            for factor in (1.0, 1.4):
                scoreset.append(
                    sum(evidence(d, mat / factor**2, x) for d, mat, x in zip(data, w, (ga, ps)))
                )
            batches.append(np.stack(scoreset, axis=1))
        a = np.concatenate(batches)
        for j, scale in enumerate((1.0, 1.4)):
            ell = a[:, j]
            weights = softmax(ell)
            scores.append(
                dict(
                    noise=scale,
                    model=mode,
                    log_ratio=logsumexp(ell) - np.log(len(a)),
                    draws=n,
                    ess=1.0 / np.sum(weights**2),
                    half_diff=logsumexp(ell[::2]) - logsumexp(ell[1::2]),
                )
            )
    out = pd.DataFrame(scores)
    for noise, b in out.groupby("noise"):
        assert list(b.model) == MODELS
        for col, p in [("nominal", NOMINAL), ("skeptical", SKEPTICAL)]:
            out.loc[b.index, col] = softmax(np.log(p) + b.log_ratio.to_numpy())
    out.to_csv(J / "weights.csv", index=False, float_format="%.10g")
    print(out.round(6).to_string(index=False))


if __name__ == "__main__":
    run()
