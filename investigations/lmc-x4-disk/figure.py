"""Redraw the out-of-sample shape, timing, and field diagnostics."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from scipy.ndimage import map_coordinates
import pandas as pd
import numpy as np
from clock import ROOT, block, wrap, slow, orbit
from wavefit import (
    timing_x,
    summary,
    dial,
    predictions,
    trainshape,
    ordinary,
    vec,
    rotate,
)
from side import onsky, block_errors, ledger

ink = "#152e47"
blue = "#006d79"
gold = "#c14a23"
gray = "#617386"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": ink,
        "axes.edgecolor": "#b7c0c9",
        "text.color": ink,
        "xtick.color": gray,
        "ytick.color": gray,
        "legend.frameon": False,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 12,
        "axes.titlesize": 13,
    }
)


def stacked(data, rows, x, M, lag, n=32):
    # Restore each sector's fitted static orbit to all three residual series.
    # Trends remain projected out. Bin both predictions on exactly the TESS sampling.
    chunks = []
    for s, (t, _, _) in data.items():
        if s < 61:
            continue
        j = block(s)
        use = abs(wrap(slow(t) - x[j] - lag)) <= 0.125
        a, Z, r, _ = rows[s]
        y = np.c_[r, Z @ vec(M[1:] * rotate(x[j])).T] + (ordinary(t) @ vec(a))[:, None]
        ix = np.floor(n * (orbit(t[use]) % 1)).astype(int)
        counts = np.bincount(ix, minlength=n)
        chunks.append(
            np.c_[counts, *[np.bincount(ix, weights=q, minlength=n) for q in y[use].T]]
        )
    tot = np.sum(chunks, axis=0)
    jack = tot - np.array(chunks)
    err = np.std(jack[:, :, 1] / jack[:, :, 0], axis=0) * np.sqrt(len(chunks) - 1)
    return (np.arange(n) + 0.5) / n, (tot[:, 1:] / tot[:, :1]).T, err


def sky(ax, data):
    # Rotate each detector into north-up sky coordinates before pooling.
    h = ledger().set_index("sector")
    north, east = np.mgrid[-48:48.5:0.5, 48:-48.5:-0.5]
    maps = []
    for name in ("early", "reserve"):
        with np.load(ROOT / (name + "-maps.npz")) as m:
            for s, img in zip(m["s"], m["images"]):
                if s not in data:
                    continue
                a = h.loc[s]
                maps.append(
                    map_coordinates(
                        img[3],
                        [
                            a.y + north * a.dyn + east * a.dye,
                            a.x + north * a.dxn + east * a.dxe,
                        ],
                        order=1,
                    )
                )
    v = np.median(maps, axis=0)
    ax.imshow(
        v,
        origin="lower",
        extent=[48.25, -48.25, -48.25, 48.25],
        cmap="magma",
        vmin=min(0.0, v.min()),
    )
    p = pd.read_csv(ROOT / "field.csv")
    ax.scatter(
        p.E,
        p.N,
        s=np.maximum(14, 140 * 10 ** (-0.32 * (p.g - 14))),
        facecolor="none",
        edgecolor="white",
        lw=1,
    )
    ax.set(xlim=(48, -48), ylim=(-48, 48), xticks=[], yticks=[])
    ax.text(
        0.055, 0.91, "N ↑   E ←", color="white", transform=ax.transAxes, fontsize=10
    )
    ax.plot([-40, -19], [-39, -39], c="white", lw=2.4)
    ax.text(-29.5, -34, "21″", ha="center", color="white")
    ax.annotate(
        "LMC X-4",
        (4, -3),
        (43, -24),
        fontsize=9.5,
        weight="bold",
        color="white",
        arrowprops={"arrowstyle": "-", "color": "white"},
    )
    ax.set_title("D   17.3 h signal")
    ax.set_xlabel("Gaia stars to G = 18.5")


def draw():
    data = onsky()
    rows, groups, c = summary(data)
    bat = timing_x()
    x = bat[:, 0]
    M = trainshape(rows, groups, x)
    fig = plt.figure(figsize=(13.4, 9.0), facecolor="white")
    fig.text(
        0.074,
        0.943,
        "LMC X-4    /    The brighter peak switches sides",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.075,
        0.902,
        "Two peaks per 33.8-hour orbit. The forecasts use 24 earlier TESS sectors and Swift X-rays. The points below use 14 later sectors.",
        fontsize=11.4,
        color=gray,
    )
    for k, lag in enumerate([-0.25, 0.25]):
        ax = fig.add_axes([0.077 + k * 0.484, 0.55, 0.406, 0.267])
        u, (a, d, b), e = stacked(data, rows, x, M, lag)
        ax.axhline(0, color="#dbe2e8", lw=0.9)
        for idx in [0.25, 0.75]:
            ax.axvspan(idx - 0.06, idx + 0.06, color="#eef3f4", zorder=-2)
        ax.plot(u, b, lw=2.6, color=blue, label="Moving pattern")
        ax.plot(u, d, lw=2.0, ls="--", color=gold, label="Fixed shape, varying scale")
        ax.errorbar(
            u,
            a,
            e,
            fmt="o",
            ms=5,
            markerfacecolor="white",
            markeredgewidth=1.25,
            color=ink,
            lw=1.3,
            label="Later TESS data",
            capsize=2,
        )
        ax.set_title(
            [
                "A   About a week before X-ray maximum",
                "B   About a week after X-ray maximum",
            ][k]
        )
        ax.set(
            xlim=(0, 1),
            xticks=np.arange(5) * 0.25,
            ylim=(-1.9, 1.85),
            xlabel="Orbital phase   ·   X-ray eclipse at 0",
        )
        ax.yaxis.set_major_locator(MultipleLocator(0.5))
        if k == 0:
            ax.set_ylabel("Light relative to the mean\n(double-wave units)")
        if k == 1:
            h, l = ax.get_legend_handles_labels()
            fig.legend(
                h,
                l,
                loc="center",
                bbox_to_anchor=(0.52, 0.445),
                ncol=3,
                handlelength=3,
                columnspacing=3,
            )
    ax = fig.add_axes([0.077, 0.123, 0.589, 0.225])
    ax.set_title("C   The X-ray timing prediction slips in the last campaign")
    i = np.arange(5)
    pred = predictions(c, x)[:, 8:].mean(-1)
    measured = dial(c)
    err = np.maximum(0.02, block_errors(rows)).max(1)
    ax.axvspan(1.5, 4.52, color="#f3f5f8", zorder=-2)
    ax.axhline(0, lw=0.8, color="#ccd5dc")
    ax.errorbar(
        i - 0.14,
        30.34 * measured[8:].mean(1),
        30.34 * err[8:],
        fmt="o",
        ms=6,
        color=ink,
        lw=1.6,
        capsize=3,
        label="Optical timing",
    )
    delta = (measured[:8].mean(1) - x[:8]).std(ddof=1)
    ax.errorbar(
        i + 0.02,
        30.34 * pred[0],
        30.34 * np.hypot(bat[8:, 1], delta),
        color=blue,
        fmt="D",
        ms=5,
        lw=1.4,
        capsize=3,
        label="Swift forecast",
    )
    ax.scatter(
        i + 0.17,
        30.34 * pred[1],
        color=gold,
        marker="_",
        linewidth=3,
        s=210,
        label="Smooth clock",
    )
    ax.set(
        xlabel="TESS sectors on the sky",
        ylabel="Delay from reference (days)",
        xlim=(-0.52, 4.52),
        ylim=(-4.1, 0.48),
        xticks=i,
        xticklabels=["62–63", "64, 66–68", "87, 89–90", "93–95", "97–98"],
    )
    ax.legend(
        ncol=3,
        loc="lower left",
        fontsize=9.7,
        borderpad=0.0,
        columnspacing=1.3,
        handlelength=1.6,
    )
    sky(fig.add_axes([0.711, 0.123, 0.229, 0.225]), data)
    fig.text(
        0.076,
        0.024,
        "A–B    Sector-deletion errors. Shading marks the two side views.      C    Mean of two correlated phase estimates.      D    Median signed TESS amplitude.",
        color=gray,
        fontsize=9.7,
    )
    fig.savefig(ROOT / "shadow.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    draw()
