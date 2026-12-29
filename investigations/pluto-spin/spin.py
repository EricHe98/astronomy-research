from obtain import *
from functools import lru_cache


@lru_cache(None)
def measurements(key):
    with np.load(ROOT / "measurements.npz", allow_pickle=False) as data:
        return data[key]


from scipy.signal import find_peaks


def sine(t, f):
    return np.column_stack([np.cos(t * 2 * np.pi * f), np.sin(t * 2 * np.pi * f)])


def spectra(t, y, ang, dy, span=(0.3, 6), over=12):
    df = 1.0 / (over * np.ptp(t))
    f = np.arange(*span, df)
    M = np.array([np.ones(len(t)), ang]).T / dy[:, None]
    Y = y / dy
    D = np.eye(len(y)) - M @ np.linalg.pinv(M)
    e = D @ Y
    X = (
        np.array(
            [
                np.cos(t[None, :] * f[:, None] * 2 * np.pi),
                np.sin(t[None, :] * f[:, None] * 2 * np.pi),
            ]
        ).transpose(1, 0, 2)
        / dy
    )
    U = np.linalg.qr((X @ D).transpose(0, 2, 1))[0].transpose(0, 2, 1)
    gain = np.sum((U @ e) ** 2, axis=1)
    return f, gain, U, e, D


def valid(z, j, strict=False):
    u = z[:, j : j + 12]
    ok = (
        ((u[:, 3].astype(int) & (~16 if not strict else -1)) == 0)
        & (np.hypot(*u[:, :2].T) < 0.85)
        & (u[:, 6] < 2.25 * u[:, 8])
        & (u[:, 7] == 0)
        & (u[:, 11] > 16)
    )
    return ok


def bins(z, j, col=4, strict=False):
    ok = valid(z, j, strict)
    out = []
    for g in np.unique(z[:, 16]):
        a = z[ok & (z[:, 16] == g)]
        if len(a) < 2:
            continue
        m = a[:, j + col] * a[:, 18] / a[:, 17] * (a[:, 1] * a[:, 2] / 1000) ** 2
        med = np.median(m)
        err = 1.4826 * np.median(abs(m - med)) * 1.253 / np.sqrt(len(m))
        out.append(
            [
                np.mean(a[:, 0]),
                -2.5 * np.log10(med),
                np.mean(a[:, 3]),
                max(0.03, 1.086 * err / med),
                len(m),
                g,
            ]
        )
    return np.array(out)


IDS = [11556, 12725, 12801, 12897, 13315, 13667]


def stats(i, m, col=4):
    z = measurements(f"stats{i}")
    inj = measurements(f"recover{i}")
    j = 25 + 12 * m
    p = inj[(inj[:, 1] == m) & (inj[:, 5] < 2.25) & (inj[:, 6] == 0)]
    ok = valid(z, j)
    p = p[ok[p[:, 0].astype(int)]]
    mean = []
    for t, y, ang, err, n, g in bins(z, j, col):
        sel = (z[:, 16] == g) & ok
        sample = p[z[p[:, 0].astype(int), 16] == g]
        q = np.array(
            [
                np.median(sample[sample[:, 2] == theta, 3 if col != 5 else 4])
                for theta in np.unique(sample[:, 2])
                if (sample[:, 2] == theta).sum() >= 2
            ]
        )
        if len(q) < 4:
            continue
        a, b, c = np.percentile(q, [16, 50, 84])
        merr = 1.086 * (c - a) / (2 * b)
        ap = measurements(f"ap{i}")[sel, m, 1]
        ratio = 1.04 * np.median(ap / z[sel, j + 4])
        diff = -2.5 * np.log10(max(ratio, 0.01))
        mean.append(
            [
                t,
                y,
                ang,
                err,
                merr,
                max(merr, err),
                n,
                g,
                *np.mean(z[sel, 4:10], axis=0),
                i,
                diff,
            ]
        )
    return np.array(mean).reshape(-1, 16)


REF = [1.829, 0.4295]
T0 = 57217.0


def combine(m, col=4, ids=IDS, clean=True):
    d = np.concatenate([stats(i, m, col) for i in ids])
    return d[abs(d[:, 15]) < 0.14] if clean else d


def X0(d, seasons=True, deg=2):
    a = d[:, 2]
    x = np.column_stack([np.ones_like(a), np.log(a + 0.06), a])
    if seasons:
        x = np.column_stack(
            [x[:, : deg + 1], (d[:, 14, None] == np.unique(d[:, 14])[1:])]
        )
    return x
