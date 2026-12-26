"""Retrospective check of finite-exposure smearing using one night at a time.
Fixed-period comparisons are diagnostics, never new or independent data.
"""

import numpy as np
import pandas as pd
from archive import LEGACY, P, S
from scipy.optimize import least_squares
from velocities import fit, model, read


def prepare(seq):
    blocks = []
    times = []
    durations = []
    indices = []
    pixels = []
    for i, (t, s, _, lines) in enumerate(seq):
        times.append(t)
        durations.append(s)
        for k, spec in enumerate(lines):
            if spec is None:
                continue
            v, y, iv = spec
            wt = np.sqrt(np.minimum(iv, np.quantile(iv, 0.975)))
            X = np.column_stack([wt, v * wt])
            Q = np.linalg.qr(X)[0]
            resid = y * wt - Q @ (Q.T @ (y * wt))
            blocks.append((v, wt, resid, Q))
            indices.append((i, k))
            pixels.append(len(y))
    ii, jj = np.array(indices).T
    # Concatenate profiles, analytically project continuum, slope and depth
    # per line/exposure. One width per transition is shared across the night.
    group = np.repeat(np.arange(len(ii)), pixels)
    v, wt, r, Q = [np.concatenate(b) for b in zip(*blocks)]

    def cost(vel, width):
        u = model(v[:, None] - vel[ii[group]], width[jj[group], None]).mean(1) * wt
        proj = (
            u
            - Q[:, 0] * np.bincount(group, u * Q[:, 0])[group]
            - Q[:, 1] * np.bincount(group, u * Q[:, 1])[group]
        )
        depth = np.minimum(
            0.0, np.bincount(group, proj * r) / np.maximum(np.bincount(group, proj**2), 1.0e-9)
        )
        return r - proj * depth[group]

    return cost, np.array(times) - times[0], np.array(durations)


def compare(seq, p, smear=True, steps=17):
    cost, t, s = prepare(seq)
    weights, init = fit([d[-1] for d in seq])
    from velocities import center

    vel = np.array([center(g.sum(0))[0] for g in weights])
    init = np.maximum(200.0, init)
    cap = (2 * np.pi * 1.3271244e11 * 1.44 / (60 * p)) ** (1 / 3)
    phase = 2 * np.pi * t / (60 * p)
    sample = 2 * np.pi * s[:, None] / (60 * p) * ((np.arange(steps) + 0.5) / steps - 0.5)
    phasegrid = phase[:, None] + sample

    def solve(a):
        gamma, K, u = a[:3]
        if smear:
            v = gamma + K * np.sin(phasegrid + u)
        else:
            v = gamma + K * (np.sin(phase + u) * np.sinc(s / (60 * p)))[:, None]
        return cost(v, a[3:])

    def start_cost(angle):
        xi = np.sin(phase + angle) * np.sinc(s / (60 * p))
        k = np.clip(
            np.nansum((xi - np.nanmean(xi)) * (vel - np.nanmean(vel)))
            / max(1.0e-8, np.sum((xi - xi.mean()) ** 2)),
            1.0,
            cap - 1.0,
        )
        zero = np.clip(np.nanmean(vel - k * xi), -490.0, 490.0)
        return np.nansum((vel - zero - k * xi) ** 2), np.r_[zero, k, angle, init]

    seeds = sorted(
        (start_cost(q) for q in np.linspace(0, 2 * np.pi, 36, endpoint=False)), key=lambda x: x[0]
    )
    results = []
    for seed in [seeds[0][1], np.r_[0.0, cap * 0.5, seeds[0][1][2] + np.pi, init]]:
        sol = least_squares(
            solve,
            seed,
            bounds=(
                np.r_[-500.0, 0.0, -np.inf, np.full(4, 115.0)],
                np.r_[500.0, cap, np.inf, np.full(4, 6500.0)],
            ),
            x_scale="jac",
            ftol=1e-9,
            max_nfev=100,
        )
        if sol.success:
            results.append(sol)
    if not results:
        raise ValueError("no converged line model")
    best = min(results, key=lambda x: x.cost)
    a = best.x
    return dict(
        period=p,
        smear=smear,
        chi=2 * best.cost,
        dof=len(best.fun) - len(a) - sum(3 for d in seq for x in d[-1] if x is not None),
        gamma=a[0],
        K=a[1],
        angle=a[2],
        widths=a[3:].tolist(),
        starts=len(results),
    )


def legacy():
    result = []
    for name, p in zip(LEGACY, [39.10, 39.8]):
        seq = read(S / name)
        for period in [p, 72.82, 2 * p]:
            for blur in [False, True]:
                row = compare(seq, period, blur)
                result.append(dict(file=name, **row))
                print(
                    name,
                    period,
                    blur,
                    round(row["chi"], 2),
                    row["dof"],
                    round(row["K"], 2),
                    row["starts"],
                    flush=True,
                )
    pd.DataFrame(result).to_csv(P / "broadening.csv", index=False, lineterminator="\n")


if __name__ == "__main__":
    legacy()
