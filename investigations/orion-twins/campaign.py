"""Each TESS sector counts once. Separate residual calibration by sector."""

import numpy as np
from timings import stats
from geometry import EPOCH
from trials import translate


def sector(s, t, y, saved=None):
    d = stats(t, y, s)
    if len(d[d.phot == 0].j.unique()) < 2:
        return d, None

    def diff(dd):
        a, b = dd.groupby("j").oc.mean()
        return b - a

    prime = d[d.phot == 0]
    gap = diff(prime)
    formal = np.sqrt(sum(np.sum(g.err**2) / len(g) ** 2 for _, g in prime.groupby("j")))
    scatter = np.sqrt(
        sum(
            (g.oc.std() ** 2 / len(g) if len(g) > 1 else 0)
            for _, g in prime.groupby("j")
        )
    )
    rivals = [diff(d[d.phot == k]) for k in [1, 2]]
    for kw in [dict(order=2), dict(order=0), dict(stretch=0.85), dict(stretch=1.05)]:
        alt = stats(t, y[:, :1], s, **kw)
        rivals.append(diff(alt[alt.phot == 0]))
    variants = np.max(np.abs(np.array(rivals) - gap))
    static, moving = (
        saved
        if saved is not None
        else [translate(t, y, s, change) for change in (0, 2.6)]
    )
    rms = np.sqrt(np.mean(np.stack([static[:, 3], moving[:, 3]]) ** 2, axis=1))
    sig = max(0.42, formal, scatter, variants, *rms)
    sn = min(prime.groupby("j").sn.mean())
    obs = (np.mean(prime.c) - EPOCH) / 365.25
    return d, dict(
        row=[obs, gap, sig],
        formal=formal,
        scatter=scatter,
        variants=rivals,
        sim=rms,
        static=static,
        moving=moving,
        sn=sn,
    )
