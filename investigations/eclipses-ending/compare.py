"""Pre-specified seasonal comparison for KIC 5731312."""

import numpy as np
from scipy.optimize import minimize_scalar
from profiles import fit, pulse, mad
from injections import physical

TARGET = 5731312


def variants(x, y, dt):
    return np.array(
        [
            fit(x, y[:, ap], dt, TARGET, deg, pow)
            for ap, deg, pow in [
                (0, 1, 1.65),
                (1, 1, 1.65),
                (2, 1, 1.65),
                (0, 2, 1.65),
                (0, 1, 1.2),
                (0, 1, 2.1),
            ]
        ]
    )


def cost(x, y, dt, width, scale):
    def score(center):
        p = pulse(x - center, dt, width, 1.65)
        m = np.array([np.ones(len(x)), x, -p]).T
        b = np.linalg.lstsq(m, y, rcond=None)[0]
        return np.sum(((y - m @ b) / scale) ** 2)

    centers = np.linspace(-0.65, 0.65, 27)
    i = np.argmin([score(a) for a in centers])
    a, b = centers[max(0, i - 1)], centers[min(len(centers) - 1, i + 1)]
    result = minimize_scalar(score, bounds=(a, b), method="bounded")
    assert result.success
    return result.fun


def fixed_tests(records):
    rows = []
    for s, c, b, w, x, y, dt in records:
        v = variants(x, y, dt)
        assert np.all(np.isfinite(v[0, 0:3]))
        fw = physical(b, w)[0]
        rows.append((s, c, fw, x, y, dt, v))
    early = []
    for s in (14, 15, 41):
        a = np.array(
            [[v[0, 1], v[0, 1] / fw] for sec, c, fw, x, y, dt, v in rows if sec == s]
        )
        early.append(np.median(a, axis=0))
    base, ratio = np.average(early, axis=0, weights=[0.25, 0.25, 0.5])
    fits = []
    for s, c, fw, x, y, dt, v in rows:
        sig = max(v[0, 6], v[0, 7])
        scores = [
            cost(x, y[:, 0], dt, h, sig) for h in (fw * ratio, base, early[-1][0])
        ]
        fits.append((s, c, fw * ratio, v, scores))
    return base, ratio, fits


def output(fits):
    for sector in sorted({a[0] for a in fits}):
        subset = [r for r in fits if r[0] == sector]
        pred = np.median([r[2] for r in subset])
        vals = np.array([r[3] for r in subset])
        scores = np.sum([r[4] for r in subset], axis=0)
        print(
            sector,
            len(vals),
            "depth",
            np.median(vals[:, :, 2], axis=0).round(2),
            "FWHM",
            np.median(vals[:, :, 1], axis=0).round(3),
            "exp",
            round(pred, 3),
            "gains",
            (scores[1:] - scores[0]).round(2),
        )
    return vals


if __name__ == "__main__":
    from profiles import windows
    from obtain import keys, CACHE
    import sys

    r = np.load(CACHE / f"orbit{TARGET}.npy")
    p = np.load(CACHE / f"coef{TARGET}.npy")
    records = []
    for stage in sys.argv[1:]:
        for k, m, s in keys(stage):
            if k != TARGET or m == "K":
                continue
            for j, c, d, w, x, y, dt, ok, *_ in windows(k, s, r, p):
                if ok and not j:
                    b = r[abs(r[:, 0] - c).argmin(), 2]
                    records.append((s, c, b, w, x, y, dt))
    base, ratio, fits = fixed_tests(records)
    print("Frozen early width and multiplier", base, ratio)
    output(fits)
