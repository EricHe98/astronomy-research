"""Injection transfer, visit support and state comparisons."""

import numpy as np

from assess import GROUPS, C, calibrate, coords, fit, roster


# Approximate an aberrated, pixel-integrated core with narrow and broad components.
# Independent of the stellar spline used to measure it.
def source(rr, wide=1):
    return sum(
        f * np.exp(-rr / (2 * (s * wide) ** 2)) / (2 * np.pi * (s * wide) ** 2)
        for f, s in [(0.412, 0.734), (0.422, 1.79), (0.166, 5.5)]
    )


def transfer(m):
    # Angular trials with the registered stellar parameters and masks held fixed.
    base = coords(m.count)
    rng = np.random.default_rng(7017)
    data = []
    for angle in np.arange(0, 360, 10):
        pos = coords(m.count, angle)
        v, cov, _t, f = fit(m, pos)
        dist = np.linalg.norm(pos[:, :, None, :] - base[:, None, :, :], axis=-1).min(
            axis=-1
        )
        k = (m.w[:, None] * f) @ cov
        dx, dy = np.moveaxis(np.einsum("ijk,ilk->ilj", m.inv, pos[m.which]), 2, 0)
        bulk = []
        for b in [0, 1]:
            off = np.column_stack([dx[m.L, b] - m.x, dy[m.L, b] - m.y])
            val = []
            for j in range(5):
                shift = rng.normal(0, 8, (m.count, 2)) if j else np.zeros((m.count, 2))
                xy = off + np.einsum("ijk,ik->ij", m.inv, shift[m.which])[m.L]
                z = source((xy * xy).sum(1), [1, 0.9, 1.1, 1, 1][j])
                val.append(
                    [
                        z[m.epoch == i] @ k[m.epoch == i, i * 2 + b]
                        for i in range(m.count)
                    ]
                )
            bulk.append(np.array(val).T)
        gain = np.stack(bulk, axis=1).reshape(-1, 5)
        data.append(np.c_[v, dist.ravel(), gain])
    return np.array(data)


def stress(rows, data, m, at=70):
    # Change the pixels before evaluating the stellar moments or calculating masks.
    rng = np.random.default_rng(4801)
    pos = coords(m.count, at)
    levels = np.tile([4.5, 2.4], m.count)
    val = fit(m, pos)[0]
    new = data["rate"].copy()
    y, x = np.mgrid[-11:12, -11:12]
    for i, img in enumerate(new):
        j = m.which[i]
        for b, where in enumerate(pos[j]):
            u, v = data["xy"][i] + m.inv[i] @ where
            z = source((x - u) ** 2 + (y - v) ** 2, [0.95, 1.05][b])
            t = rows[i]["t"]
            img += rng.poisson(t * levels[2 * j + b] * z) / t
    after = calibrate(rows, dict(data, rate=new))
    return (fit(after, pos)[0] - val) / levels


def detail(d):
    for j, raw in enumerate(d.transpose(1, 0, 2)):
        ctrl = raw[raw[:, 1] > 80]
        x = ctrl[:, 0]
        med = np.median(x)
        noise = x.std(ddof=1)
        gain = ctrl[:, 2:]
        print(
            "slot",
            j,
            "offset",
            round(med, 3),
            "sd",
            round(noise, 3),
            "gain",
            np.round(np.percentile(gain, [16, 50, 84]), 3),
            "centered",
            round(raw[0, 2], 3),
            "z",
            round((raw[0, 0] - med) / noise, 2),
        )
        for flux in [1.2, 5.7] if j % 2 == 0 else [1.0, 2.41]:
            trials = x[:, None] - med + gain * flux
            print(flux, np.sum(trials > 3 * noise), trials.size)


if __name__ == "__main__":
    import sys

    n = int(sys.argv[1])
    rows, data = roster(GROUPS[:n])
    m = calibrate(rows, data)
    d = transfer(m)
    detail(d)
    np.save(C / f"fake{n}.npy", d)
    print("unfrozen response", stress(rows, data, m))
