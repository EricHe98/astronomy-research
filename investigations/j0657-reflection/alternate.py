"""Test for a coherent difference between neighboring 187-minute brightness cycles."""

import json

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from archive65 import PAL, PER, POS, Time, Z, bjd, get, sector_data
from photometry import from_helio, red_file


def test(data, p=PER):
    # Fit shared brightness waveform (two harmonics) and test the two terms which
    # change sign one brightness cycle later. Residualize both sides identically.
    blocks = []
    for t, y, s, dt, Q in data:
        cycles = (t - 59276) * 1440 / p - 0.335
        h = np.array([1.0, 2.0, 0.5, 1.5])
        phi = 2 * np.pi * cycles[:, None] * h
        factor = np.sinc(np.broadcast_to(dt, len(t))[:, None] * h / p)
        X = np.stack([factor * np.cos(phi), factor * np.sin(phi)], axis=2).reshape(len(t), -1)
        if Q is None:
            X = np.column_stack([np.ones(len(t)), X])
        else:
            X -= Q @ (Q.T @ X)
        blocks.append((np.floor(t), X / s[:, None], y / s))
    d, x, y = [np.concatenate(z) for z in zip(*blocks)]
    _, j = np.unique(d, return_inverse=True)
    n = max(j) + 1

    def fit(X):
        M = np.linalg.inv(X.T @ X) @ X.T
        b = M @ y
        res = y - X @ b
        return b, res, M

    b0, res0, _ = fit(x[:, :-4])
    b, res, m = fit(x)

    def daily(z):
        return np.array([np.bincount(j, weights=u) for u in m * z])

    rng = np.random.default_rng(310159)
    u = daily(res) * np.sqrt(n / (n - 1))
    err = np.sqrt((u * u).sum(1))
    signs = rng.choice([-1.0, 1.0], size=(16384, n))
    null = signs @ daily(res0)[-4:].T
    v = np.linalg.inv(null.T @ null / len(null))
    beta = b[-4:]
    statistic = beta @ v @ beta
    false = np.sum(((null @ v) * null).sum(1) >= statistic)
    noise = np.linalg.norm(signs @ u[-4:-2].T, axis=1)
    # A conditional upper scale for the fundamental vector using the triangle inequality.
    return dict(
        N=len(y),
        days=int(n),
        coefficients=b[-8:].tolist(),
        errors=err[-8:].tolist(),
        sin_cos_norms=np.linalg.norm(b[-8:].reshape(-1, 2), axis=1).tolist(),
        estimated_upper95=np.linalg.norm(beta[:2]) + np.quantile(noise, 0.95),
        p=(1 + int(false)) / 16385,
        del_chi2=float(res0 @ res0 - res @ res),
    )


def run():
    g = pd.read_csv(Z / "J0657_gaia.csv")
    t = Time(g.g_obs_time.to_numpy() + 55197, format="mjd", scale="tcb").tdb.mjd
    curves = {
        "Gaia": [
            (
                t,
                g.g_mag.to_numpy(),
                np.hypot(1.085736 / g.g_flux_over_error.to_numpy(), 0.006),
                0,
                None,
            )
        ]
    }
    ids = [411204100011640, 411204100011642]
    red = pq.read_table(red_file(), filters=[("objectid", "in", ids)]).to_pandas()
    for a in red.itertuples():
        q = (
            pd.DataFrame(dict(t=a.hmjd, y=a.mag, s=a.magerr, c=a.catflags))
            .query("c==0 and s>0")
            .drop_duplicates("t", keep=False)
        )
        curves["r" if a.objectid == ids[0] else "west"] = [
            (
                from_helio(q.t.to_numpy(), POS),
                q.y.to_numpy(),
                np.hypot(q.s.to_numpy(), 0.01),
                0.5,
                None,
            )
        ]
    for oid in [411104100007125, 1404111200012581, 1404211200019678, 411304100017681]:
        q = get(oid).query("catflags==0 and magerr>0").drop_duplicates("expid", keep=False)
        t = bjd(q.mjd + q.exptime / 172800, PAL, POS, "utc")
        curves[str(oid)] = [
            (
                t,
                q.mag.to_numpy(),
                np.hypot(q.magerr.to_numpy(), 0.01),
                q.exptime.to_numpy() / 60,
                None,
            )
        ]
    all_blocks = []
    for sector in [33, 87, 111]:
        _, parts = sector_data(sector)
        z = [
            (t, -y / frac, np.full(len(t), np.std(y, ddof=3) / frac), dt, Q)
            for t, dt, Q, y, frac in parts
        ]
        all_blocks += z
        curves["s" + str(sector)] = z
    curves["TESS"] = all_blocks
    records = {}
    for k, blocks in curves.items():
        record = test(blocks)
        record["period_stress"] = [test(blocks, p)["p"] for p in [187.2514, 187.2517]]
        records[k] = record
        print(
            k,
            record["N"],
            np.round(record["sin_cos_norms"], 5),
            round(record["estimated_upper95"], 5),
            round(record["p"], 5),
            flush=True,
        )
    (Z / "odd26.json").write_text(
        json.dumps(records, indent=2, allow_nan=False), encoding="utf8", newline="\n"
    )


if __name__ == "__main__":
    run()
