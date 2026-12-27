"""Negative controls and paired injections on actual control scans."""

import numpy as np
from sky import MEMBERS, D, basis, load, predict, scan, speed
from velocities import rv_samples


def calibrate(data):
    rng = np.random.default_rng(33417)
    controls = [(k, row) for k, row in data.items() if "control" in row]
    test = [k for k in MEMBERS if k != 5325]
    out = []
    sims = []
    for i, (k, row) in enumerate(controls):
        x = np.array(row["al"])
        p, delta, null = scan(x)
        tag = row["control"] if row["control"] in test else test[i % len(test)]
        fake = {**data[tag], "al": row["al"]}
        f = predict(tag, fake)
        out.append(
            (
                k,
                tag,
                len(x),
                p,
                delta,
                null,
                f["gain"],
                f["ok"],
                row["g"] - data[row["control"]]["g"],
            )
        )
        # Repeat the nine estimable member waveforms on each of the 42 controls.
        # Draw the latent orbit from the external uncertainty, retain the nominal
        # spectroscopic solution in recovery. The two light levels use identical scans.
        for tag in test:
            real = data[tag]
            z = rv_samples(real, 1, rng)[1:, :4]
            c = rng.uniform(-1.0, 1.0)
            w = rng.uniform(0, 2 * np.pi)
            a = 0.5 * (z[0, 0] / 365.25 / 1.8) ** (2.0 / 3.0) / D
            b, d = a * np.cos(w), a * np.sin(w)
            orbit = (basis(x, z)[0] @ np.array([b, d, c * b, c * d])) * x[:, 4]
            K = speed(z, a, c)[0]
            for scale in (1.0, 0.7):
                y = x.copy()
                y[:, 3] += scale * orbit
                f = predict(tag, {**real, "al": y}, n=128)
                sims.append((k, tag, scale, c, K, f["gain"], f["ok"], f["K"][0] / K, f["errK"] / K))
    return np.array(out), np.array(sims)


def describe(control, sims):
    print(
        "controls n, median/max abs dG, max search, max fixed, counts search/target >=25 and full pass"
    )
    print(
        len(control),
        np.percentile(abs(control[:, 8]), [50, 100]),
        control[:, 4].max(),
        control[:, 6].max(),
        (control[:, 4] >= 25).sum(),
        (control[:, 6] >= 25).sum(),
        control[:, 7].sum(),
    )
    for a in [1.0, 0.7]:
        w = sims[sims[:, 2] == a]
        r = w[w[:, 6] > 0]
        print(
            a,
            len(w),
            (w[:, 5] >= 25).sum(),
            len(r),
            np.round(np.percentile(r[:, 7], [16, 50, 84]), 3),
            np.round(np.mean(abs(r[:, 7] - a) <= r[:, 8]), 3),
            np.mean(r[:, 7] >= 0.95),
        )
        for tag in np.unique(w[:, 1]):
            print(int(tag), sum(r[:, 1] == tag), end=" / ")
        print()
        # Diagnostic selection experiment, one passing case per retained shape.
        # Reuse of controls limits precision. This is not an empirical p-value.
        group = []
        for tag in [4348, 4581, 4970, 5434, 8104]:
            valid = r[r[:, 1] == tag]
            group.append(valid[np.random.default_rng(790 + tag).integers(len(valid), size=10000)])
        mat = np.stack(group, axis=1)
        distinct = np.all(np.diff(np.sort(mat[:, :, 0], axis=1), axis=1) > 0, axis=1)
        ratio = mat[distinct, :, 7]
        weights = 1.0 / (mat[distinct, :, 8] ** 2)
        est = (ratio * weights).sum(1) / weights.sum(1)
        print("conditional group quantiles", np.percentile(est, [2.5, 50, 97.5]))


if __name__ == "__main__":
    describe(*calibrate(load()))
