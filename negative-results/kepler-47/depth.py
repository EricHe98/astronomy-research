"""Measure eclipse cores and equal-duration off-phase tests."""

from photometry import light, SECTORS
import numpy as np
import pandas as pd


def series():
    from astropy.io import fits

    for num in list(range(-2, -19, -1)) + [100 + s for s in SECTORS]:
        with fits.open(light(num)) as h:
            d = h[1].data
            bjd = d["TIME"].astype(float) + h[1].header["BJDREFI"]
            ok = d["SAP_QUALITY" if num < 0 else "QUALITY"] == 0
            sap = d["SAP_FLUX"].astype(float)
            pdc = d["PDCSAP_FLUX"].astype(float)
            ok &= np.isfinite(bjd + sap + pdc)
            yield num, h[1].header["CROWDSAP"], bjd[ok], np.array([sap[ok], pdc[ok]])


def cores():
    rows = []
    for num, crowd, bjd, y in series():
        for epoch, period, offset in [
            (2454963.246137, 7.44837568, -1),
            (2454959.427964, 7.44837596, 0),
        ] + [
            (2454959.427964, 7.44837596, j / 100)
            for j in range(1, 100)
            if min(j, 100 - j, abs(j - 51)) >= 7
        ]:
            t0 = epoch + offset * period * (offset > 0)
            for j in range(
                int(np.ceil((bjd.min() - t0) / period)),
                int(np.floor((bjd.max() - t0) / period)) + 1,
            ):
                center = t0 + period * j
                lo, hi = bjd.searchsorted(center + np.array([-7, 7]) / 24)
                dt = 24 * (bjd[lo:hi] - center)
                sides = np.abs(dt) > 3
                middle = np.abs(dt) <= 2 / 3
                if middle.sum() < (2 if num < 0 else 24) or min(
                    sum(dt < -3), sum(dt > 3)
                ) < (4 if num < 0 else 65):
                    continue
                gain = np.polyfit(dt[sides], y[:, lo:hi][:, sides].T, 1)
                val = 1 - y[:, lo:hi][:, middle] / (
                    gain[0, :, None] * dt[middle] + gain[1, :, None]
                )
                rows.append([num, crowd, offset, center, *np.mean(val, 1)])
    return pd.DataFrame(rows, columns=["id", "crowd", "offset", "bjd", "sap", "pdc"])


def summary(d):
    for mission, x in d.groupby(d.id > 0):
        print("TESS" if mission else "Kepler")
        for col in ("pdc", "sap"):
            g = x.pivot_table(index="offset", columns="id", values=col, aggfunc="mean")
            print(col)
            for j in (-1, 0):
                row = g.loc[j].dropna()
                print(
                    j,
                    len(row),
                    x[x.offset == j].events.sum(),
                    round(100 * row.mean(), 4),
                    round(100 * row.sem(), 4),
                    np.round(100 * row.values, 2),
                )
            ratio = g.loc[0] / g.loc[-1]
            null = g.loc[g.index > 0].mean(axis=1)
            print(
                "ratio",
                ratio.mean().round(5),
                ratio.sem().round(5),
                "null range",
                np.round([100 * null.min(), 100 * null.max()], 3),
            )


if __name__ == "__main__":
    d = (
        cores()
        .groupby(["id", "offset"], as_index=False)
        .agg(events=("bjd", "size"), sap=("sap", "mean"), pdc=("pdc", "mean"))
    )
    d.to_csv("eclipses.csv", index=False, float_format="%.10g")
    summary(d)
