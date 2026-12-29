"""Independent error blocks for the eclipse comparison and detector-space checks."""

import numpy as np
from profiles import pulse, fit, mad
from compare import TARGET, fixed_tests

GROUPS = ((14, 15), (41,), (54, 55), (74,), (81, 82))


def budget(fits, inj):
    med = {}
    qerr = {}
    for sec in sum(GROUPS, ()):
        obs = np.array([v for s, c, w, v, stat in fits if s == sec])
        v = obs[:, 0, :]
        n = len(obs)
        assert np.isfinite(v).all()
        med[sec] = np.median(obs[:, :, 1:3], axis=0)
        test = inj[
            (inj[:, 0] == sec)
            & (inj[:, 2] == (72 if sec <= 15 else 50 if sec <= 55 else 23))
        ]
        dist = test[:, 6:8] - test[:, [4, 2]]
        lo, bias, hi = np.percentile(dist, [16, 50, 84], axis=0)
        scatter = np.maximum.reduce(
            [
                np.std(v[:, 1:3], axis=0, ddof=1),
                np.median(v[:, 4:6], axis=0),
                (hi - lo) / 2,
            ]
        )
        qerr[sec] = np.hypot(1.2533 * scatter / np.sqrt(n), bias)
    grid = []
    err = []
    for group in GROUPS:
        x = np.array([med[s] for s in group])
        grid.append(np.mean(x, axis=0))
        noise = np.sqrt(np.sum(np.square([qerr[s] for s in group]), axis=0)) / len(
            group
        )
        err.append(np.hypot(noise, np.ptp(x[:, 0, :], axis=0) / 2))
    grid = np.array(grid)
    err = np.array(err)
    alt = np.mean(grid[:2], axis=0) - np.mean(grid[-2:], axis=0)
    common = np.max(np.abs(alt - alt[0]), axis=0)
    scale = np.sqrt(np.sum(err[[0, 1, 3, 4]] ** 2, axis=0) / 4 + common**2)
    return grid, err, alt, common, scale


def difference(x, clean, dt, xy, center, width):
    # Difference counts in each pixel. Both a trend and an intercept per pixel.
    t = pulse(x - center, dt, width, 1.65)
    m = np.c_[np.ones(len(x)), x, -t]
    d = np.linalg.lstsq(m, clean.reshape(len(x), -1), rcond=None)[0][-1].reshape(11, 11)
    yy, xx = np.indices(d.shape)
    return d, np.stack((xx - xy[0], yy - xy[1]))


def locate(d, p):
    radii = np.hypot(*p)
    # Signed centroid in the local region, background from the outer pixels.
    z = (d - np.median(d[radii > 3])) * (radii < 2.5)
    return (p * z).sum(axis=(1, 2)) / z.sum(), z.sum()


def collect(stages):
    from obtain import keys, CACHE
    from profiles import windows
    from injections import trials, background, extract

    r = np.load(CACHE / f"orbit{TARGET}.npy")
    p = np.load(CACHE / f"coef{TARGET}.npy")
    records = []
    img = {}
    inj = []
    for stage in stages:
        for k, m, s in keys(stage):
            if k != TARGET or m != "S":
                continue
            z = extract(k, s)
            if z is None:
                continue
            trial = trials(list(background(z, r, p, k)), s)
            inj.append(trial)
            for j, c, d, w, x, y, dt, ok, clean, xy, _ in windows(k, s, r, p):
                if ok and not j:
                    b = r[abs(r[:, 0] - c).argmin(), 2]
                    records.append((s, c, b, w, x, y, dt))
                    img[c] = (x, clean, dt, xy)
    return records, img, np.concatenate(inj)


if __name__ == "__main__":
    records, img, inj = collect(("early", "middle", "last"))
    base, ratio, fits = fixed_tests(records)
    grid, err, alt, common, scale = budget(fits, inj)
    print("width in hours, depth in ppt")
    print(np.c_[grid[:, 0, :], err].round(4))
    print(
        "changes",
        alt.round(4),
        "max delta",
        common,
        "scale",
        scale,
        "ratio",
        alt[0] / scale,
    )
    for s in sum(GROUPS, ()):
        x = [difference(*img[c], *v[0, :2]) for sec, c, w, v, sc in fits if sec == s]
        (dx, dy), rate = locate(np.mean([d for d, _ in x], axis=0), x[0][1])
        print(s, np.round([dx, dy, rate], 3))
