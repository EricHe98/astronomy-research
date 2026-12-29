"""Fit cross-validated distortion plates and five-parameter sky trajectories."""

import numpy as np
import pandas as pd
from pathlib import Path

LENS = "5853498713190525696"
S1, S2 = "5853498713199899264", "5853498713190524032"


def load(style="epsf"):
    return pd.concat(
        [
            pd.read_csv(p, dtype={"source_id": str})
            for p in sorted(Path("../../data/cache/lens", style).glob("*.csv"))
        ],
        ignore_index=True,
    )


def feature(d, model):
    pos = (
        d[["me", "mn"]].values / 4e4
        if "wcs" in model
        else (d[["gx", "gy"]].values - 1024) / 1e3
    )
    x, y = pos.T
    return np.column_stack(
        [np.ones(len(x)), x, y] + ([x * x, y * y, x * y] if "quad" in model else [])
    )


def calibrate(data, model="gdc", split=5):
    out = []
    for frame, d in data.groupby("frame"):
        d = d.copy()
        idx = d.source_id.isin([S1, S2, LENS]).values
        folds = d.source_id.map(lambda s: (int(s) // 128) % split).values.copy()
        folds[idx] = -1
        E = d[["E", "N"]].values
        lens = E[d.source_id == LENS][0]
        d[["le", "ln"]] = np.tile(lens, (len(d), 1))
        sep = np.maximum(30, d.sep.values)
        expected = E + 8.144 * 0.12 * 767 * (E - lens) / sep[:, None] ** 2
        usable = (
            (d.flux > 1000)
            & (d.flux < 270000)
            & (d.bad == 0)
            & (d.q < 0.20)
            & (d.dist < 1.9)
            & (d.sig < 0.045)
        )
        ref = (
            usable
            & (d.ruwe < 1.35)
            & (d.parallax_error < 0.55)
            & (d.neighbor > 800)
            & (d.sep > 3000)
            & (d.ipd_frac_multi_peak <= 1)
            & ~idx
        )
        X = feature(d, model)
        pred = np.full_like(E, np.nan)
        count = np.zeros(len(d))
        for g in range(-1, split):
            train = ref.values & (folds != g)
            if train.sum() < 15:
                continue
            w = train.astype(float)
            for j in range(6):
                coef = np.linalg.lstsq(
                    X * w[:, None], expected * w[:, None], rcond=None
                )[0]
                residual = np.linalg.norm(X @ coef - expected, axis=1)
                scale = max(1.3, np.median(residual[train]) * 1.8)
                w = train / np.sqrt(1 + (residual / scale) ** 4)
            if g == -1 and model == "gdc":
                for i, b in enumerate(coef.ravel()):
                    d["coef" + str(i)] = b
            sel = folds == g
            pred[sel] = X[sel] @ coef
            count[sel] = (w > 0.4).sum()
        d[["east", "north"]] = pred
        d["ref"] = ref
        d["ntie"] = count
        d["good"] = usable & (count >= 14)
        d["re"] = d.east - d.E
        d["rn"] = d.north - d.N
        out.append(d)
    return pd.concat(out, ignore_index=True)


def short_stars(d):
    # Separate signal-to-noise cut for the 0.48 s images. No lens residual cut.
    return d[
        (d.flux > 300)
        & (d.bad == 0)
        & (d.q < 0.35)
        & (d.dist < 1.9)
        & (d.sig < 0.12)
        & (
            (d.source_id == LENS)
            | (
                (d.ruwe < 1.4)
                & (d.parallax_error < 0.55)
                & (d.neighbor > 800)
                & (d.sep > 3000)
                & (d.ipd_frac_multi_peak <= 1)
                & ~d.source_id.isin([S1, S2])
            )
        )
    ].copy()


def short_plates(raw):
    rows = []
    for frame, d in short_stars(raw).groupby("frame"):
        lens = d.source_id == LENS
        if lens.sum() != 1 or (~lens).sum() < 8:
            continue
        X = feature(d, "gdc")
        E = d[["E", "N"]].values
        pos = E[lens][0]
        expected = (
            E
            + 8.144
            * 0.12
            * 767
            * (E - pos)
            / np.maximum(d.sep.values, 30)[:, None] ** 2
        )
        train = ~lens.to_numpy()
        w = train.astype(float)
        for j in range(6):
            coef = np.linalg.lstsq(X * w[:, None], expected * w[:, None], rcond=None)[0]
            residual = np.linalg.norm(X @ coef - expected, axis=1)
            w = train / np.sqrt(
                1 + (residual / max(1.3, np.median(residual[train]) * 1.8)) ** 4
            )
        if (w > 0.4).sum() < 7:
            continue
        row = d[lens].iloc[0]
        rows.append(
            [
                frame,
                frame[:6],
                row.mjd,
                row.roll,
                row.pe,
                row.pn,
                *((X[lens] @ coef)[0] - pos),
                train.sum(),
            ]
        )
    return pd.DataFrame(rows, columns="frame visit mjd roll pe pn re rn nref".split())
