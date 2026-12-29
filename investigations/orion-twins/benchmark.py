"""Discovery tests. Labels A and B specify the shorter A-to-B gap only."""

import numpy as np
from scipy.optimize import least_squares
from astropy.timeseries import BoxLeastSquares


def cyc(x, p):
    return x - p * np.rint(x / p)


def blind(t, y, period=None, refine=True):
    t = np.array(t)
    y = np.array(y)
    y = y - np.median(y)
    if period is None:
        m = BoxLeastSquares(t, y)
        f = np.arange(1 / 15, 1 / 3, 0.012 / np.ptp(t))
        res = m.power(1 / f, [0.10, 0.15, 0.2, 0.27], oversample=6)
        fits = []
        for _ in range(8):
            j = np.argmax(res.power)
            answer = blind(t, y, res.period[j])
            fits.append(answer)
            res.power[np.abs(f - f[j]) < 1 / np.ptp(t)] = 0
        return min(fits, key=lambda z: z[-1])
    # Disjoint centers, penalizing sparse support. Fit no published shapes.
    ph = np.arange(1000) * period / 1000
    dt = cyc(t[:, None] - ph, period)
    mask = np.abs(dt) < 0.1
    score = -(mask.T @ y) / np.sqrt(mask.sum(0).clip(1))
    a = ph[score.argmax()]
    score[np.abs(cyc(ph - a, period)) < 0.5] = -np.inf
    b = ph[score.argmax()]
    if (b - a) % period > period / 2:
        a, b = b, a
    initial = (period, np.median(t) + cyc(a - np.median(t), period), (b - a) % period)

    def profile(z):
        p, epoch, gap = z[:3]
        return sum(
            depth * np.exp(-0.5 * (cyc(t - epoch - off, p) / s) ** 2)
            for off, depth, s in [(0, *z[3:5]), (gap, *z[5:7])]
        )

    if refine:
        fit = least_squares(
            lambda z: y + profile(z),
            [*initial, 0.3, 0.10, 0.3, 0.10],
            bounds=(
                [0.995 * period, initial[1] - 0.35, 0.3, 0, 0.03, 0, 0.03],
                [
                    1.005 * period,
                    initial[1] + 0.35,
                    0.56 * period,
                    0.8,
                    0.25,
                    0.8,
                    0.25,
                ],
            ),
            loss="soft_l1",
            f_scale=0.03,
        )
        return np.r_[fit.x, fit.cost]
    return initial
