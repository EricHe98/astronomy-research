"""Positive, time-integrated pulse test. D chooses the template, V only evaluates it."""

import numpy as np


def scatter(y):
    return np.median(np.abs(y - np.median(y))) * 1.4826022185


def widths(o):
    return np.unique(np.clip(o["duration"] * np.array([0.5, 0.75, 1, 1.25, 1.5]), 1.5 / 24, 1.0))


def grid(o):
    # Uniform bank in displacement at the first and last predicted events.
    # Half-width spacing at both endpoints bounds it everywhere in between.
    n0, n1 = np.min([k for s, k, a in o["events"]]), np.max([k for s, k, a in o["events"]])
    R = np.array([[1, n0], [1, n1]])
    lim = min(0.05 * o["period"], 2.0)
    step = widths(o).min() / 2
    V = R @ o["cov"] @ R.T
    # Traverse the ellipse along its long support, resolving the conditional short axis.
    sx, sy = np.sqrt(np.diag(V))
    if sy > sx:
        R = R[::-1].copy()
        V = V[::-1, ::-1]
        sx, sy = sy, sx
    slope = V[0, 1] / V[0, 0]
    scale = np.sqrt(max(0, V[1, 1] - V[0, 1] ** 2 / V[0, 0]))
    extent = min(lim, 2.5 * sx)
    bank = []
    for x in np.linspace(-extent, extent, 2 * int(np.ceil(extent / step)) + 1):
        radius = scale * np.sqrt(max(0, 6.25 - (x / sx) ** 2))
        center = slope * x
        for y in center + np.arange(-int(radius / step), int(radius / step) + 1) * step:
            if abs(y) <= lim + 1e-9:
                bank.append([x, y])
    return np.linalg.solve(R, np.array(bank).T).T


class Curve:
    def __init__(self, t, y, dt, meta):
        self.t, self.dt, self.meta = t, dt, meta
        self.y = 1000 * (y / np.median(y) - 1)
        self.epoch = t[0]
        self.x = t - self.epoch
        self.sums = np.column_stack(
            [np.zeros(4), np.cumsum(np.array([self.x, self.x**2, self.y, self.x * self.y]), axis=1)]
        )
        self.white = scatter(np.diff(self.y)[np.diff(t) < 1.5 * dt]) / np.sqrt(2)
        self.noise = {}

    def measure(self, centers, w):
        # End samples enter with their true fractional exposure. The integral, epoch
        # moment and square norm of the box suffice for a linear continuum.
        t = self.t
        dt = self.dt
        a, b, c, d = np.searchsorted(t, centers + np.array([[-2.5], [-0.75], [0.75], [2.5]]) * w)
        n = b - a + d - c
        X, X2, Y, XY = self.sums[:, b] - self.sums[:, a] + self.sums[:, d] - self.sums[:, c]
        lo = centers - 0.5 * w
        hi = centers + 0.5 * w
        l = np.searchsorted(t, lo - 0.5 * dt, side="right")
        r = np.searchsorted(t, hi + 0.5 * dt, side="left")
        j = np.minimum(l, len(t) - 1)
        k = np.maximum(0, r - 1)
        left = np.clip(0.5 + (lo - t[j]) / dt, 0, 1)
        right = np.clip(0.5 + (t[k] - hi) / dt, 0, 1)
        area = r - l - left - right
        norm = r - l - left * (2 - left) - right * (2 - right)
        inside = self.sums[:, r] - self.sums[:, l]
        x = inside[0] - left * self.x[j] - right * self.x[k]
        y = inside[2] - left * self.y[j] - right * self.y[k]
        with np.errstate(invalid="ignore", divide="ignore"):
            sxx = X2 - X**2 / n
            dx = x - area * X / n
            slope = (XY - X * Y / n) / sxx
            amp = (y - area * Y / n - dx * slope) / norm
            err = self.white * np.sqrt(norm + area**2 / n + dx**2 / sxx) / norm
        ok = (
            (b - a >= 3)
            & (d - c >= 3)
            & (r - l >= 3)
            & (area * dt >= 0.5 * w)
            & np.isfinite(amp)
            & np.isfinite(err)
            & (err > 0)
        )
        return np.where(ok, amp, 0.0), np.where(ok, err, np.inf)

    def contrast(self, centers, w):
        if w not in self.noise:
            a, e = self.measure(np.arange(self.t[0], self.t[-1], w / 3), w)
            ok = np.isfinite(e)
            self.noise[w] = scatter(a[ok]) if ok.sum() >= 10 else np.inf
        a, e = self.measure(centers, w)
        return a, np.maximum(e, self.noise[w])


def combine(num, den):
    with np.errstate(invalid="ignore", divide="ignore"):
        return (
            np.where(den > 0, num / den, 0.0),
            np.where(den > 0, den**-0.5, np.inf),
            np.where(den > 0, num / np.sqrt(den), 0.0),
        )


def scan(o, curves, part="D", forecast=None, shift=0.0):
    bank = grid(o) if forecast is None else np.array([[forecast["dt"], forecast["dp"]]])
    wc = widths(o) if forecast is None else [forecast["width"]]
    best = None
    for w in wc:
        num = np.zeros(len(bank))
        den = num.copy()
        points = []
        for s, k, a in o["events"]:
            if a != part or s not in curves:
                continue
            xx = o["tc"] + k * o["period"] + bank[:, 0] + k * bank[:, 1] + shift
            amp, err = curves[s].contrast(xx, w)
            num += amp / err**2
            den += err**-2
            points.append((s, k, xx, amp, err))
        A, E, S = combine(num, den)
        j = S.argmax()
        if not np.isfinite(E[j]) or (best and S[j] <= best["snr"]):
            continue
        rec = [
            dict(sector=s, cycle=k, t=x[j], ppt=y[j], se=e[j])
            for s, k, x, y, e in points
            if np.isfinite(e[j])
        ]
        best = dict(width=w, dt=bank[j, 0], dp=bank[j, 1], snr=S[j], ppt=A[j], se=E[j], events=rec)
    return best


def decide(d, v):
    if not d or not v:
        return dict(passed=False, reason="coverage")
    z = (d["ppt"] - v["ppt"]) / np.hypot(d["se"], v["se"])
    a, e, s = combine(
        sum(b["ppt"] / b["se"] ** 2 for b in [d, v]), sum(b["se"] ** -2 for b in [d, v])
    )
    return dict(
        passed=bool(d["snr"] >= 4 and v["snr"] >= 3 and abs(z) <= 3 and s >= 6),
        difference_sigma=z,
        snr=float(s),
        ppt=float(a),
        se=float(e),
    )
