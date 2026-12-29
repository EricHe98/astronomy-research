"""Compare the change in the interval between the two kinds of eclipse."""

from dataclasses import dataclass
import numpy as np
from calibrate import SEASONS, FLOOR, recovery
from orbits import STAR, ref, predictions, DAY
from eclipses import times

CAMPAIGN = {
    14: 14,
    15: 14,
    40: 41,
    41: 41,
    54: 54,
    55: 54,
    74: 74,
    75: 74,
    81: 81,
    82: 81,
}
# Approximate TESS footprints from the SPOC CAOM inventory, rounded
# outwards. Used only to publish an advance forecast and size power.
SPANS = {
    14: (58682, 58710),
    15: (58710, 58737),
    40: (59390, 59419),
    41: (59419, 59446),
    54: (59769, 59797),
    55: (59796, 59825),
    74: (60311, 60339),
    75: (60339, 60367),
    81: (60505, 60533),
    82: (60532, 60559),
}


def scheduled(n):
    for k in (0, 1):
        for c in range(300):
            t = ref(n, k, c)
            for sec, (start, stop) in SPANS.items():
                if sec == 40 and n == 34:
                    continue
                if start <= t + 49999.5 < stop:
                    yield dict(
                        n=n,
                        k=k,
                        cycle=c,
                        base=t,
                        group=sec,
                        sec=0.0,
                        err=0.0,
                        status="ok",
                    )
                    break


@dataclass
class Data:
    k: np.ndarray
    c: np.ndarray
    t: np.ndarray
    y: np.ndarray
    e: np.ndarray
    group: np.ndarray

    def subset(self, use):
        return Data(
            *(x[use] for x in (self.k, self.c, self.t, self.y, self.e, self.group))
        )

    def design(self):
        return np.column_stack([1 - self.k, self.k, (self.t - 5500) / 25.0])

    def pull(self, motion):
        return motion[self.k, self.c]


def series(rows, cal=None):
    r = [v for v in rows if v["status"] == "ok"]
    n = r[0]["n"]
    a = lambda col: np.array([x[col] for x in r])
    k = a("k")
    e = a("err")
    group = a("group")
    if cal is not None:
        report = np.array([recovery(cal, n, i) for i in (0, 1)])
        e = np.maximum(report[k, 3], e * np.maximum(1.0, report[k, 5]))
        group = np.array([CAMPAIGN[j] for j in group])
    return Data(
        k, a("cycle"), a("base"), a("sec"), np.hypot(e, np.array(FLOOR[n])[k]), group
    )


def fit(x, y, err):
    return np.linalg.lstsq(x / err[:, None], y / err, rcond=None)[0]


def forecast(K, motion):
    x = K.design()
    b = fit(x, K.y - K.pull(motion), K.e)
    return lambda T: T.pull(motion) + T.design() @ b


def differences(K, T, P):
    # Return observed and predicted changes of (secondary minus primary)
    # relative to the same affine two-epoch extrapolation.
    null, gr, full = P
    models = [forecast(K, v)(T) for v in P]
    resid = np.column_stack([T.y, *models[1:]]) - models[0][:, None]
    rows = []
    for j in sorted(set(T.group)):
        g = T.group == j
        s = [g & (T.k == i) for i in (0, 1)]
        if not all(v.any() for v in s):
            continue
        w = [v / T.e**2 for v in s]
        L = w[1] / w[1].sum() - w[0] / w[0].sum()
        sig = np.sqrt(sum(1 / v.sum() for v in w) + 25**2)
        rows.append([j, T.t[g].mean(), s[0].sum(), s[1].sum(), sig, *(L @ resid)])
    return np.array(rows)


def test(D):
    sec, t, n0, n1, e, y, g, f = D.T
    df = f - g
    cost = lambda z: np.sum(((y - z) / e) ** 2)
    info = np.sum((df / e) ** 2)
    value = np.sum((y - g) * df / e**2) / info
    score = ((y - g) / e) ** 2 - ((y - f) / e) ** 2
    return np.array(
        [
            cost(0.0),
            cost(g),
            cost(f),
            score.sum(),
            score.sum() - score.max(),
            value,
            1.0 / np.sqrt(info),
        ]
    )


def empirical(D, cal, n, trials=16384):
    # Use just one control interval per type per season, even when the
    # experiment can average multiple eclipses. Preserve the control identity.
    rng = np.random.default_rng(8340 + n)
    draws = []
    for sec in D[:, 0]:
        take = cal[(cal[:, 0] == n) & (cal[:, 1] == sec) & np.isfinite(cal[:, 7])]
        a, b = [take[take[:, 2] == k] for k in [0, 1]]
        i, j = np.nonzero(abs(a[:, None, 4] - b[None, :, 4]) > 2.1)
        draws.append(
            rng.choice(b[j, 7] - a[i, 7], trials) + rng.normal(0.0, 25.0, trials)
        )
    offsets = np.array(draws).T
    e, y, g, f = D.T[4:]
    delta = f - g
    info = sum((delta / e) ** 2)
    proj = offsets @ (delta / e**2)
    out = []
    for m in (0.0, 1.0):
        v = m + proj / info
        gain = 2 * proj + (2 * m - 1) * info
        worst = gain - np.max(
            2 * (offsets + m * delta) * delta / e**2 - (delta / e) ** 2, axis=1
        )
        out.append(
            [
                trials,
                sum((gain >= 9) & (worst > 0) & (v * np.sqrt(info) >= 3)),
                np.std(v),
                np.mean(v),
            ]
        )
    return np.array(out)
