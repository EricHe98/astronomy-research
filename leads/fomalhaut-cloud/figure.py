"""Redraw the deciding figure from the compact record alone."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle

from motion import T0, TH, predictions
from score import PRED
from stis import A, B, S, combine, smooth
from verify import astrometry, local, stats
from webb import POS, STEP, filt

ink, sub, blue, red, teal = "#16263c", "#415772", "#20529b", "#b52f36", "#006d66"
gold = "#ffca64"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titleweight": "bold",
        "text.color": ink,
        "axes.labelcolor": ink,
        "ytick.color": sub,
        "xtick.color": sub,
        "axes.edgecolor": "#adc0ce",
        "font.family": "DejaVu Sans",
    }
)
cm = LinearSegmentedColormap.from_list(
    "noise", ["#060b18", "#162642", "#3c5778", "#93bace", "#deedf0", "#ffffff"]
)


def section(fig, x, y, label):
    fig.text(x, y, label, size=13.3, weight="bold", va="baseline")


def main():
    e = np.load("evidence.npz")
    fig = plt.figure(figsize=(14.4, 8.4), facecolor="white")
    fig.text(
        0.047,
        0.937,
        "Fomalhaut  /  A possible return of the second collision cloud",
        size=22,
        weight="bold",
    )
    fig.text(
        0.048,
        0.894,
        "Suggestive   ·   Both Hubble groups show a peak near the prediction. The fixed-position test fell short and Webb did not confirm it.",
        color=sub,
        size=12.2,
    )
    mid = np.array([-9.61, 8.515])
    titles = [
        "Hubble  ·  Sep 2023",
        "Aug 2025  ·  odd visits",
        "Aug 2025  ·  even visits",
        "Aug 2025  ·  combined",
        "Webb  ·  Jul 2025",
    ]
    for j, d in enumerate(
        [e["train"], e["all"][:3], e["all"][3:], e["all"], e["f090w_stamps"][1]]
    ):
        ax = fig.add_axes([0.047 + 0.1825 * j, 0.545, 0.172, 0.296])
        ref = [A, PRED, PRED, PRED, POS][j]
        if j == 4:
            m = filt(d.mean(0), 1)
            info = e["f090wroll"][0]
            step = STEP
        else:
            m = smooth(combine(d))
            info = local(d, ref)[0]
            step = S
        m = (m - info[2]) / info[3]
        xy = np.rint(ref / step) * step - mid
        h = len(m) / 2 * step
        im = ax.imshow(
            m,
            origin="lower",
            extent=(xy[0] - h, xy[0] + h, xy[1] - h, xy[1] + h),
            cmap=cm,
            vmin=-2,
            vmax=5,
            interpolation="bilinear",
        )
        ax.set(xlim=(0.50, -0.50), ylim=(-0.50, 0.50), xticks=[], yticks=[])
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_title(titles[j], loc="left", fontsize=10.6, pad=8)
        if j == 0:
            ax.plot([0.43, 0.23], [-0.42, -0.42], color="white", lw=2)
            ax.text(0.33, -0.385, "0.20″", ha="center", color="white", fontsize=9)
            ax.text(0.43, 0.39, "N ↑   E ←", color="white", fontsize=9)
        ax.add_artist(Circle(ref - mid, 0.15, edgecolor=gold, lw=1.4, fill=False))
        if j:
            ax.plot(*(A - mid), marker="+", mew=1.5, ms=10, color="#ff99b5")
        ax.text(
            0.945,
            0.055,
            f"{info[0]:+.2f}" if j == 4 else f"{(info[0] - info[2]) / info[3]:+.2f}",
            ha="right",
            color="white",
            transform=ax.transAxes,
            size=11,
            weight="bold",
            bbox={"facecolor": ink, "alpha": 0.78, "edgecolor": "none", "pad": 2.8},
        )
    fig.text(
        0.047,
        0.505,
        "1″ fields  ·  gold rings mark 0.15″ search radii  ·  pink + marks the 2023 position  ·  numbers give the score at each ring’s center",
        size=10.2,
    )
    cb = fig.colorbar(
        im,
        cax=fig.add_axes([0.823, 0.508, 0.125, 0.012]),
        orientation="horizontal",
        ticks=[-2, 0, 2, 5],
    )
    cb.ax.tick_params(labelsize=8, length=2)
    section(fig, 0.047, 0.427, "Where would the cloud be in 2025?")
    ax = fig.add_axes([0.107, 0.124, 0.33, 0.260])
    pos, err, *_ = astrometry(e)
    pred = predictions(TH)
    # plot the north component only, relative to the published 2023 ordinate
    w = (TH - T0) / 357.7
    f_err = np.hypot((1 - w) * 21, w * 22)
    measures = [
        (A[1], 21),
        (B[1], 22),
        (pos[1], err[1] * 1e3),
        (pred["fast"][1], f_err),
        (pred["circular"][1], 21),
    ]
    for j, (p, unc) in enumerate(measures):
        c = [ink, sub, teal, blue, blue][j]
        ax.errorbar(
            j,
            (p - A[1]) * 1000,
            yerr=unc,
            fmt="o" if j < 3 else "s",
            mfc="white" if j in (1, 3, 4) else c,
            mew=1.6,
            capsize=4,
            ms=8,
            color=c,
            lw=1.6,
        )
    ax.axhline(0, c=sub, lw=1, ls="--")
    ax.axvline(2.5, lw=1, c="#c9d2de")
    ax.set(
        ylim=(-48, 288),
        xlim=(-0.5, 4.5),
        ylabel="North of 2023 position (mas)",
        xticks=range(5),
        xticklabels=["2023", "2024 ?", "2025 ?", "Fast", "Circular"],
    )
    ax.text(0.03, 0.925, "Positions", color=sub, transform=ax.transAxes, fontsize=10)
    ax.text(0.965, 0.06, "Predictions", color=blue, transform=ax.transAxes, ha="right")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e3ebef")
    ax.spines[["top", "right"]].set_visible(False)
    fig.text(
        0.047,
        0.041,
        "Bars show one error scale. Circular includes the starting-position error only.",
        size=9.4,
        color=sub,
    )
    section(fig, 0.514, 0.427, "The fixed tests fell short")
    ax = fig.add_axes([0.667, 0.125, 0.265, 0.260])
    t = stats(e["all_test"])
    values = [t[0], t[1], e["f090wroll"][0, 0], max(e["f090wroll"][:, 1])]
    labels = [
        "Hubble  ·  fixed",
        "Hubble  ·  searched",
        "Webb  ·  fixed",
        "Webb  ·  searched",
    ]
    for y, val in enumerate(values):
        col = teal if y % 2 else blue
        ax.barh(y, val, height=0.48, color=col)
        ax.text(val + 0.09, y, f"{val:.2f}", va="center", weight="bold")
    for j, x in [(0, 4), (2, 3)]:
        ax.plot([x, x], [j - 0.36, j + 0.36], color=red, lw=2.3)
        ax.text(x + 0.1, j, "gate", color=red, va="center", size=9)
    ax.set(
        yticks=range(4),
        yticklabels=labels,
        xlim=(0, 5.2),
        ylim=(3.45, -0.55),
        xticks=range(6),
        xlabel="Signal / local scatter",
    )
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=8)
    ax.grid(axis="x", color="#e3ebef")
    ax.set_axisbelow(True)
    fig.text(
        0.514,
        0.041,
        "0/1,345 Hubble and 603/973 Webb comparison searches reached the respective peaks.",
        size=9.4,
        color=sub,
    )
    fig.savefig("cloud.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    main()
