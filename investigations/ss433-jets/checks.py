"""Secondary line identifications and adversarial checks."""

import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d
from jet import data, forecast, arm_of, C_KMS, STEP, LINES
from optical import dates
from profiles import NIGHTS
from scipy.signal import find_peaks
from transfer import measured


def line_strength(a, t, w, z, sigma):
    center = w * (1 + z)
    arm = "UVB" if center < 546 else "VIS" if center < 1002 else "NIR"
    x, y, g, base, e = data(a, t, arm)
    v = C_KMS * np.log(x / center)
    use = (np.abs(v) < 4000) & g
    kernel = np.exp(-0.5 * (v / sigma) ** 2)
    if (
        use.sum() < 52
        or kernel[use] @ kernel[use] < 0.70 * np.sqrt(np.pi) * sigma / STEP
    ):
        return np.nan
    m = np.c_[kernel[use], v[use] / 4000, np.ones(use.sum())]
    return np.linalg.lstsq(m, y[use].clip(-0.35, 3), rcond=None)[0][0]


def helium(a):
    tests = []
    for t in dates(a):
        if t < 58000:
            continue
        ha, ir = measured(a, t, True)
        for j, h in enumerate(ha):
            if not h[-1]:
                continue
            z, s = h[0], h[3]
            row = []
            for w in [468.57, 541.15, 1012.36]:
                f = line_strength(a, t, w, z, s)
                offsets = np.arange(5000, 15001, 400)
                q = np.array(
                    [
                        line_strength(a, t, w, (1 + z) * np.exp(d / C_KMS) - 1, s)
                        for d in np.r_[-offsets, offsets]
                    ]
                )
                q = q[np.isfinite(q)]
                if not np.isfinite(f) or len(q) < 10:
                    row.append([np.nan] * 3)
                else:
                    row.append(
                        [f, np.quantile(q, 0.90), (1 + sum(q >= f)) / (len(q) + 1)]
                    )
            tests.append([t, j, *np.ravel(row)])
    tests = np.array(tests)
    print(
        "He II branches, rows show MJD, side, then height, off-site P90 and rank at each transition"
    )
    for r in tests:
        print(int(r[0]), int(r[1]), r[2:].round(3))
    return tests


def split(a):
    for t in dates(a):
        if t < 58000:
            continue
        x, y, g, b, e = data(a, t, "VIS")
        s = gaussian_filter1d(np.nan_to_num(y), 2)
        peaks = find_peaks(s, height=0.12, prominence=0.08, distance=9)[0]
        p = forecast(t)
        z = x / LINES["Ha"] - 1
        for j in range(2):
            idx = peaks[(abs(z[peaks] - p[j]) < 0.05) & g[peaks]]
            for l, r in zip(idx, idx[1:]):
                if 1500 < STEP * (r - l) < 5000 and g[l : r + 1].all():
                    print(
                        t,
                        j,
                        "candidate split",
                        z[[l, r]].round(5),
                        "spacing",
                        round(C_KMS * np.log(x[r] / x[l])),
                    )


def packets(a):
    # Retrospective check of the two consecutive May splits, not a new search.
    # Allow different line strengths and widths for the same three velocities.
    guesses = np.array([-0.0323, -0.02435, -0.0182]) * C_KMS
    q = []
    for t in [58254, 58255]:
        for line in ["Ha", "Pb"]:
            arm = arm_of(line, -0.026)
            x, y, g, b, e = data(a, t, arm)
            z = x / LINES[line] - 1
            use = g & (z > -0.043) & (z < -0.011)
            v = C_KMS * z[use]
            f = (y[use] + 1) * b[use]
            f = f / np.median(f)
            u = (v - v.mean()) / np.ptp(v)
            q.append((v, f, u))

    def solve(group, adjust):
        def residual(p):
            out = []
            for k, (v, y, u) in enumerate(group):
                c, m, *rest = p[3 + 8 * k : 11 + 8 * k]
                amp, width = np.reshape(rest, (2, 3))
                signal = amp @ np.exp(
                    -0.5 * ((v[None, :] - p[:3, None]) / width[:, None]) ** 2
                )
                out.extend(c + m * u + signal - y)
            return np.array(out)

        n = len(group)
        r = least_squares(
            residual,
            np.r_[guesses, [0.75, 0, 0.3, 0.3, 0.3, 800, 500, 500] * n],
            bounds=(
                np.r_[guesses - adjust, [0, -1, 0, 0, 0, 240, 240, 240] * n],
                np.r_[guesses + adjust, [2, 1, 4, 4, 4, 1800, 1800, 1800] * n],
            ),
            loss="soft_l1",
            f_scale=0.03,
            x_scale="jac",
        )
        assert r.success
        return r.x[:3], r.x[3:].reshape(-1, 8), np.sqrt(np.mean(r.fun**2))

    centers, m, rms = solve(q, 500)
    print(
        "shared centers",
        np.round(centers / C_KMS, 6),
        "heights",
        m[:, 2:5].round(3),
        "widths",
        m[:, 5:].round(),
        "RMS",
        round(rms, 4),
    )
    for i, (v, y, u) in enumerate(q):
        free, ma, rm = solve([q[i]], 500)

        def one(p):
            c, s, h, w, k, z = p
            return (
                c
                + s * u
                + h * np.exp(-0.5 * ((v - z) / np.where(v < z, w, k)) ** 2)
                - y
            )

        sols = [
            least_squares(
                one,
                [0.8, 0, 0.5, 750, 750, z],
                bounds=([0, -1, 0, 240, 240, v.min()], [2, 1, 4, 4500, 4500, v.max()]),
                x_scale="jac",
            )
            for z in guesses
        ]
        print(
            i,
            "individual centers",
            np.round(free / C_KMS, 5),
            "RMS single/free",
            round(min(np.sqrt(np.mean(r.fun**2)) for r in sols), 4),
            round(rm, 4),
        )
    return centers, m


def fixed_features(a):
    rows = []
    for t in NIGHTS:
        v = []
        for lab, arm in [
            (587.56, "VIS"),
            (667.82, "VIS"),
            (706.52, "VIS"),
            (1281.81, "NIR"),
            (2165.53, "NIR"),
        ]:
            x, y, _, _, _ = data(a, t, arm)
            u = (x / lab - 1) * C_KMS
            good = abs(u) < 650
            v.append(u[good][np.nanargmax(y[good])])
        rows.append(v)
    rows = np.array(rows)
    print("Stationary features, km/s", rows.round().astype(int))
    return rows
