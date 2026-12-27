from clocks import prepare, C
import numpy as np, pandas as pd

BENCH = ["J0831+0013", "J0857+0342", "J0736+1622", "J1337+3952"]


def calibrate(d, nsim=64):
    t = d.time.values - d.time.iloc[0]
    step = 1 / (12 * np.ptp(t))
    s = d.s.values / 86400
    w = 1 / (d.err.values**2 + 225)
    assert d.id.nunique() == 1
    rng = np.random.default_rng([3190, int(d.id.iloc[0])])
    p = np.exp(rng.uniform(np.log(30), np.log(480), nsim))
    f0 = 1440 / p
    phase = rng.uniform(-np.pi, np.pi, len(p))
    n = len(d)
    sin = 140 * np.sinc(s[:, None] * f0) * np.sin(phase + 2 * np.pi * t[:, None] * f0)
    v = rng.normal(size=(n, 2 * nsim)) / np.sqrt(w[:, None])
    v[:, nsim:] += sin
    freqs = np.arange(0.5, 80, step)
    best = np.full(v.shape[1], -np.inf)
    fr = best.copy()
    for k in range(0, len(freqs), 6000):
        f = freqs[k : k + 6000]
        a = np.multiply.outer(f, 2 * np.pi * t)
        h = np.sinc(np.multiply.outer(f, s))
        u = np.sin(a) * h
        c = np.cos(a) * h
        for is_d in (True, False):
            i = np.flatnonzero((d.site == "D").values == is_d)
            if len(i):
                wt = w[i] / w[i].sum()
                u[:, i] -= (u[:, i] @ wt)[:, None]
                c[:, i] -= (c[:, i] @ wt)[:, None]
        xx = u * u @ w
        yy = c * c @ w
        xy = c * u @ w
        xu = u @ (v * w[:, None])
        xc = c @ (v * w[:, None])
        power = (
            yy[:, None] * xu * xu + xx[:, None] * xc * xc - 2 * xy[:, None] * xc * xu
        ) / np.maximum(1.0e-24, xx * yy - xy**2)[:, None]
        arg = np.argmax(power, axis=0)
        score = power[arg, np.arange(len(arg))]
        fr = np.where(score > best, f[arg], fr)
        best = np.maximum(best, score)
    return pd.DataFrame(
        dict(
            star=d.name.iloc[0],
            truth=np.r_[np.zeros(nsim), p],
            recovery=1440 / fr,
            gain=best,
        )
    )


if __name__ == "__main__":
    rv = prepare()
    b = pd.concat([calibrate(rv[rv.name == s]) for s in BENCH])
    b.to_csv(C / "sim.csv", index=False)
    print(
        b.groupby("star").apply(
            lambda d: (
                (d.query("truth==0").gain > 45).sum(),
                (d.query("truth>0").gain > 45).sum(),
                ((d.gain > 45) & (abs(d.recovery - d.truth) < 0.01 * d.truth)).sum(),
            )
        )
    )
