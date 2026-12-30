"""External comparison on independent KOINet nights."""

import numpy as np
from model import profile, signal, K

GKEYS = ("9b_2_wis", "9b_3_cah", "9b_4_liv", "9b_5_not", "9c_3_not", "9b_9_not")
NIGHTS = (GKEYS[:4], GKEYS[4:5], GKEYS[5:])
SHIFTS = np.arange(-60, 61) * 0.5


def transit(row, j, rs):
    _, t, r, v = row
    d = 48 * np.sqrt(max(0, ((1 + K[j]) * rs) ** 2 - r * r)) / v
    return [t, d, r / rs]


def forecast(q, raw, rs):
    out = {}
    for k, h in raw.items():
        j = int(k[1] == "c")
        a = q[q[:, 0] == j]
        out[k] = transit(a[np.argmin(abs(a[:, 1] - np.mean(h[:, 0]) + 2450000))], j, rs)
    return out


def prepare(a, pred, j, order=0, limb=(0.35, 0.28), shifts=SHIFTS):
    t0, d, b = pred
    t = (a[:, 0] - 2450000 - t0) * 24
    dt = np.median(np.diff(t))
    y = (a[:, 1] - 1) / a[:, 2]
    if order == 0:
        base = a[:, 3:]
        base = base[:, np.all(np.isfinite(base), axis=0)]
    else:
        base = np.vander(t, order + 1)
    B = base / a[:, 2, None]
    B = B / np.maximum(1.0e-9, np.linalg.norm(B, axis=0))
    Q, s, _ = np.linalg.svd(B, full_matrices=False)
    Q = Q[:, s > s[0] * 1.0e-9]
    y -= Q @ (Q.T @ y)
    loss = (
        signal(t[:, None] - shifts[None, :] / 60, dt, profile(j, d, limb, b))
        / 1000
        / a[:, 2, None]
    )
    X = loss - Q @ (Q.T @ loss)
    return Q, y, X


def gain(y, X):
    return np.maximum(0, -y @ X) ** 2 / np.maximum(1.0e-10, (X**2).sum(axis=0))


def night(raw, preds, order=0, limb=(0.35, 0.28), groups=NIGHTS, shifts=SHIFTS):
    results = []
    for group in groups:
        c = []
        for row in preds:
            g = 0
            for k in group:
                _, y, X = prepare(raw[k], row[k], int(k[1] == "c"), order, limb, shifts)
                g = g + gain(y, X)
            c.append(g)
        c = np.array(c)
        results.append(
            [
                c[1, len(shifts) // 2] - c[0, len(shifts) // 2],
                c[1].max() - c[0].max(),
                *shifts[np.argmax(c, axis=1)],
            ]
        )
    return np.array(results)


def sign_test(raw, preds, blocks, seed=440, draws=4096):
    """Conditional wild-residual stress. Flip entire clock blocks across sites."""
    rng = np.random.default_rng(seed)
    totals = []
    for group in NIGHTS:
        mins = min(raw[k][0, 0] for k in group)
        signs = rng.choice([-1.0, 1.0], size=(draws, 48))
        sums = np.zeros((2, draws, 2))
        for k in group:
            a = raw[k]
            j = int(k[1] == "c")
            Q, y, X = prepare(a, preds[0][k], j, shifts=np.array([0.0]))
            U = prepare(a, preds[1][k], j, shifts=np.array([0.0]))[2]
            model = np.column_stack([X, U])
            model /= np.linalg.norm(model, axis=0)
            # All data sets from the same night get the same time-dependent signs.
            b = np.floor((a[:, 0] - mins) * 1440 / blocks).astype(int)
            for idx, m in enumerate(model.T):
                fit = m * min(0, y @ m)
                err = y - fit
                # Each column is orthogonal to Q, so no baseline refit needed.
                trial = fit @ model + signs[:, b] @ (err[:, None] * model)
                sums[idx] += np.minimum(0, trial) ** 2
        totals.append(sums[:, :, 1] - sums[:, :, 0])
    return np.array(totals)


def nanshan(w, q, rs, sites=(0, 1)):
    """Wang Fig. 2 sensitivity. Profile a common time shift about plot zero."""
    raw = {}
    pred = []
    for j in sites:
        t, y = w[w[:, 0] == j, 1:].T
        rms = np.median(abs(np.diff(y))) / 0.954
        raw[f"9b_{j}"] = np.column_stack(
            [t / 24 + 2450000, y, np.full_like(t, rms), np.ones_like(t)]
        )
    for model, r in zip(q, rs):
        b = model[model[:, 0] == 0]
        _, d, impact = transit(b[np.argmin(abs(b[:, 1] - 7633.19))], 0, r)
        pred.append({k: (0, d, impact) for k in raw})
    return np.vstack(
        [
            night(raw, pred, order=i, limb=(0.37, 0.28), groups=[list(raw)])
            for i in (0, 1, 2)
        ]
    )
