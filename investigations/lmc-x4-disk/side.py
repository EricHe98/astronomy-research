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


def physics(data, x, angle=59.3, width=0.045):
    """Illustrative shapes. No unique inversion of disk geometry."""
    train = []
    held = []
    for s, (t, f, c) in data.items():
        o = orbit(t)
        q = slow(t) - x[block(s)]
        xi = np.arccos(-np.sin(np.deg2rad(angle)) * np.cos(TWOPI * o))
        vis = (np.sin(xi) + (np.pi - xi) * np.cos(xi)) / np.pi
        Z = trig(q)
        cap = trig(o + q) * vis[:, None]
        da = Z * np.exp(-0.5 * (wrap(o) / width) ** 2)[:, None]
        db = Z * np.exp(-0.5 * (wrap(o - 0.5) / width) ** 2)[:, None]
        D = trig(o[:, None] * [1, 2, 1, 2] + q[:, None] * [1, 1, -1, -1])
        # Fit the unresolved slow wave in the nuisance subspace for every model.
        U = np.c_[nuisance(t, c), Z, trig(o[:, None] * np.arange(1, 7))]
        fit = np.linalg.lstsq(np.c_[U, D], f[:, 0], rcond=None)[0]
        A = np.hypot(*fit[-18:-16])
        a = subtract(proj(U), np.c_[cap, da, db, Z * vis[:, None], D, f[:, 0] / A])
        (train if s < 61 else held).append(a)
    a = np.vstack(train)
    parts = {
        "steady": [],
        "heated face": [6, 7],
        "moving illumination": [0, 1],
        "changing eclipses": [2, 3, 4, 5],
        "moving plus fixed": [0, 1, 6, 7],
        "both": [0, 1, 2, 3, 4, 5],
        "four waves": list(range(8, 16)),
    }
    tests = {}
    for label, use in parts.items():
        p = np.linalg.lstsq(a[:, use], a[:, -1], rcond=None)[0]
        tests[label] = np.array(
            [np.mean((m[:, -1] - m[:, use] @ p) ** 2) for m in held]
        )
    return tests


def block_errors(rows):
    """Jackknife the two optical hands by sector, before the plotting floor."""
    from wavefit import dial

    def h(index):
        return dial(solve(np.vstack([np.c_[rows[s][1], rows[s][2]] for s in index])))

    bounds = []
    for j in range(13):
        ids = [s for s in rows if block(s) == j]
        out = [wrap(h([k for k in ids if k != s]) - h(ids)) for s in ids]
        bounds.append(np.std(out, axis=0) * np.sqrt(len(out) - 1))
    return np.array(bounds)


def drift(co, x):
    from wavefit import BLOCKS, dial

    t = np.array([0.5 * (a + b) for _, _, a, b in BLOCKS])
    u = proj(np.c_[np.ones(len(t)), t - t.mean()])
    dx = subtract(u, x)
    dy = subtract(u, dial(co).mean(1))
    return (dx @ dy) / (dx @ dx)


def negatives(data, x):
    """Four sideband amplitudes in unnormalized detector units at each field aperture."""
    cols = []
    for s, (t, y, c) in data.items():
        from wavefit import sides

        _, r, u = prep(t, y, c)
        cols.append(
            np.c_[
                subtract(u, sides(t, slow(t) - x[block(s)])),
                r[:, [0] + list(range(3, 15))],
            ]
        )
    k = np.vstack(cols)
    return column(np.linalg.lstsq(k[:, :8], k[:, 8:], rcond=None)[0]).T
