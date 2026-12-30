"""Explicit tests for the weaker side of the orbital double wave."""

from wavefit import (
    ROOT,
    np,
    TWOPI,
    phase,
    wrap,
    load,
    slow,
    orbit,
    block,
    CAMPAIGN,
    timing_x,
    prep,
    column,
    vec,
    solve,
    subtract,
    proj,
    trig,
    nuisance,
)
import pandas as pd


def ledger():
    return pd.concat(
        [pd.read_csv(ROOT / (f + ".csv")) for f in ["early", "reserve"]],
        ignore_index=True,
    )


def onsky():
    # One-based physical CCD coordinates of the first pixel in each cutout.
    info = ledger()
    inc = info.first_col.between(45, 2092 - 12) & info.first_row.between(1, 2048 - 12)
    assert list(info.sector[~inc]) == [61, 96]
    src = load() | load("reserve")
    return {s: src[s] for s in info.sector[inc]}


def residuals(a, x, extended=False, ap=0, cut=0.33, npc=6, cubic=True):
    out = {}
    for s, (t, f, c) in a.items():
        o = orbit(t, cubic)
        q = slow(t) - x[block(s)]
        X = np.c_[nuisance(t, c, npc, cut), trig(o[:, None] * np.arange(1, 7))]
        if extended:
            pairs = [
                (k, j)
                for k in range(1, 5)
                for j in (-3, -2, -1, 1, 2, 3)
                if k > 2 or abs(j) > 1
            ]
            X = np.c_[X, trig(np.array([k * o + j * q for k, j in pairs]).T)]
        D = trig(o[:, None] * [1, 2, 1, 2] + q[:, None] * [1, 1, -1, -1])
        y = f[:, ap]
        b = np.linalg.lstsq(np.c_[X, D], y, rcond=None)[0]
        m = nuisance(t, c, npc, cut).shape[1]
        amp = np.hypot(*b[m + 2 : m + 4])
        u = proj(X)
        Z = subtract(u, D)
        r = subtract(u, y) / amp
        out[s] = np.c_[Z, r]
    return out


def rivals(rows):
    # Removing a wave changes the optimal estimates of the others.
    train = np.vstack([d for s, d in rows.items() if s < 61])
    Z, y = train[:, :8], train[:, 8]
    full = solve(train)
    lower0 = np.r_[np.linalg.lstsq(Z[:, :6], y, rcond=None)[0], 0.0, 0.0]
    # Give a symmetric rival a free direction, but tie upper/lower magnitudes
    # by requiring the second wave to stay aligned with orbital conjunction.
    U = np.c_[Z[:, [0, 1, 4, 5]], Z[:, 2] + Z[:, 6], Z[:, 3] - Z[:, 7]]
    p = np.linalg.lstsq(U, y, rcond=None)[0]
    symmetric = p[[0, 1, 4, 5, 2, 3, 4, 5]] * [1, 1, 1, 1, 1, 1, 1, -1]
    ms = np.array([lower0, symmetric, vec(full)])
    loss = np.array(
        [
            np.mean((d[:, -1, None] - d[:, :8] @ ms.T) ** 2, axis=0)
            for s, d in rows.items()
            if s >= 61
        ]
    )
    return ms, loss


def campaign(rows):
    return np.array(
        [
            solve(np.vstack([d for s, d in rows.items() if CAMPAIGN[block(s)] == i]))
            for i in range(4)
        ]
    )


def jack(rows):
    def metrics(z):
        return np.r_[-z[3].real, abs(z), abs(z[3] / z[1])]

    full = metrics(solve(np.vstack(list(rows.values()))))
    err = []
    for by in [lambda s: s, block, lambda s: CAMPAIGN[block(s)]]:
        ids = set(map(by, rows))
        sample = [
            metrics(solve(np.vstack([d for s, d in rows.items() if by(s) != i])))
            for i in ids
        ]
        err.append(np.std(sample, axis=0) * np.sqrt(len(ids) - 1))
    return np.array([full] + err)


def effects(rows):
    # Range of amplitude and shift of the double wave, not stellar eclipse timings.
    grid = np.exp(1j * TWOPI * np.arange(4096) / 4096.0)
    c = campaign(rows)
    v = 1 - c[:, 1, None] / grid - c[:, 3, None] * grid
    return np.c_[
        abs(v).min(1), abs(v).max(1), np.max(abs(phase(v)), axis=1) * 1.40836 * 12
    ]
