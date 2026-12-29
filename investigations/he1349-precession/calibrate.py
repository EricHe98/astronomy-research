"""Archive controls and independent artificial calcium triplets."""

import numpy as np
from moments import CA, C, measure


def calibrate(rows, n=512):
    rng = np.random.default_rng(546875)
    null = []
    for h, a in rows:
        for shift in [-510, -450, -405, -350, -300, -265, 260, 315, 375]:
            v = measure(a, h["bc"], shift=shift)
            if v is not None:
                null.append([round(h["mjd"], 3), shift, v["z"], int(v["passed"])])
    # Construct clean and injected observations, keeping the noise,
    # detector flags and atmospheric residuals in adjacent continua.
    old = [(h, a) for h, a in rows if h["group"] == "old" and h["mjd"] > 55700]
    res = []
    empty = []
    for j in range(n):
        h, a = old[j % len(old)]
        w, f, e, q = a[:, (a[0] >= 8380) & (a[0] <= 8780)]
        wb = w * (1 + h["bc"] / C)
        vel = (wb[None, :] / CA[:, None] - 1) * C
        use = (abs(vel).min(axis=0) > 1100) & (abs(wb - 8446) > 22) & np.isfinite(f + e) & (e > 0)
        base = np.polyval(np.polyfit(w[use] - 8550, f[use], 2), w - 8550)
        # Random blocks of real non-line standardized residuals.
        std = (f - base) / np.where(e > 0, e, 1)
        starts = np.flatnonzero(np.convolve(use.astype(int), np.ones(11), "valid") == 11)
        idx = (rng.choice(starts, (len(w) + 10) // 11)[:, None] + np.arange(11)).flatten()[: len(w)]
        obs = np.stack([w, base + std[idx] * e, e, q])
        emp = measure(obs, h["bc"])
        empty.append(emp is not None and emp["passed"])
        # Two independent broadened horns plus a shallow central shelf.
        blue, red = rng.uniform(190, 355, 2)
        width = rng.uniform(45, 102, 2)
        frac = rng.uniform(0.08, 0.92)
        profile = (
            frac * np.exp(-0.5 * ((vel + blue) / width[0]) ** 2) / width[0]
            + (1 - frac) * np.exp(-0.5 * ((vel - red) / width[1]) ** 2) / width[1]
            + 0.2 * np.exp(-0.5 * (vel / 175) ** 2) / 175
        )
        area = rng.uniform(1.1, 2.1) * rng.uniform(0.82, 1.18, 3)
        profile *= area[:, None] / np.sum(profile * np.gradient(w), axis=1)[:, None]
        true = np.mean(
            [np.interp(0.5 * p.sum(), np.cumsum(p) - 0.5 * p, v) for p, v in zip(profile, vel)]
        )
        obs[1] += base * profile.sum(axis=0)
        u = measure(obs, h["bc"])
        if u is not None and u["passed"]:
            res.append([true, u["median_v"]])
    v, t = np.array(res).T
    d = t - v
    strong = abs(v) > 90
    return dict(
        placements=null,
        shifted_pass=int(sum(r[3] for r in null)),
        n=n,
        empty=int(sum(empty)),
        pass_injected=len(v),
        bias=np.median(d),
        absolute=np.percentile(abs(d), [50, 68, 90, 95]),
        signed=int(strong.sum()),
        right=int((v[strong] * t[strong] > 0).sum()),
    )
