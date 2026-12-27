"""Rebuild the evidence figure from the numeric replay."""

import numpy as np
from matplotlib import use

use("Agg")
import matplotlib.pyplot as plt
from crossings import visits
from halo import medians
from screen import masks

INK = "#182f41"
BLUE = "#116c80"
CLAY = "#bb4e2f"
GRAY = "#546977"
VIOLET = "#77529c"
LIGHT = "#edf4f6"


def plot(path, x, forecasts_data, j, vis, near, center, pc, sig, days, skew, alt):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.labelcolor": INK,
            "text.color": INK,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "axes.edgecolor": "#bacad1",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.labelpad": 6,
        }
    )
    fig, ax = plt.subplots(2, 2, figsize=(14.5, 9.6))
    fig.subplots_adjust(left=0.076, bottom=0.128, top=0.82, right=0.971, hspace=0.60, wspace=0.235)
    fig.text(
        0.035,
        0.946,
        "R CrB  /  A wide, off-centre glow during a deep fade",
        weight="bold",
        fontsize=20,
    )
    fig.text(
        0.036,
        0.904,
        "The centre of light shifted east. A single fixed neighbour struggles to explain both the shift and the shape.",
        fontsize=12,
        color=GRAY,
    )
    for q, l in zip(
        ax.flat,
        [
            "A    One deep fade in five years of data",
            "B    The fixed shift misses the recovery",
            "C    The light is broader than a point",
            "D    The 191 mas pair predicts too much skew",
        ],
    ):
        q.set_title(l, loc="left", fontweight="bold", color=INK, pad=25, fontsize=13)
        q.grid(axis="y", lw=0.65, color="#d9e2e7")
        q.set_axisbelow(True)

    def sub(q, s):
        q.text(0, 1.033, s, transform=q.transAxes, fontsize=9.6, color=GRAY)

    a, b, c, d = ax.flat
    dm, ref, deep, v, h = masks(x)
    date = 2000 + (x[:, 0] - 51545) / 365.25
    sub(a, "117 matched crossings  ·  lower on the plot means fainter")
    for mask, col in [(~deep, GRAY), (deep & ~h, BLUE), (deep & h, VIOLET)]:
        a.scatter(date[mask], x[mask, 11], c=col, s=22, edgecolors="white", lw=0.45)
    a.axhline(np.percentile(x[:, 11], 10) + 3, linestyle=":", color=GRAY)
    a.text(2017.56, 8.88, "Deep-fade threshold", color=GRAY, fontsize=9)
    a.set(xlim=(2014.8, 2020.25), ylim=(14.4, 5.48), ylabel="Gaia G magnitude", xlabel="Year (TCB)")
    # Schematic only. East is left in a sky view.
    a.text(2017.63, 10.35, "Sky view  ·  schematic", weight="bold", fontsize=9.4)
    a.annotate(
        "",
        (2017.57, 11.99),
        (2018.99, 11.99),
        arrowprops=dict(arrowstyle="-|>", lw=1.7, color=BLUE),
    )
    a.scatter([2019.03], [11.99], s=115, facecolors="white", edgecolors=INK, lw=1.8)
    a.scatter([2017.95], [11.99], s=400, alpha=0.12, c=BLUE, edgecolors="none")
    a.scatter([2017.95], [11.99], s=42, c=BLUE)
    a.text(2017.95, 13.16, "Faint light\n(east)", ha="center", va="center", color=BLUE, fontsize=9)
    a.text(2019.03, 13.16, "Bright\nposition", ha="center", va="center", fontsize=9)
    y, u, w = forecasts_data
    sub(b, "Projected along each scan  ·  the same sky offset can change sign")
    g = visits(x[:, 0])[deep]
    obs = medians(y[deep], g)
    spread = np.array([np.std(y[deep][g == k]) for k in np.unique(g)])
    err = np.maximum(medians(x[deep, 4], g), spread)
    ix = np.arange(1, len(v) + 1)
    b.axvspan(7.5, 11.6, color="#f4edf9", zorder=-1)
    b.text(9.55, -14.9, "Withheld", ha="center", color=VIOLET, weight="bold", fontsize=9)
    b.axhline(0, color=GRAY, linestyle=":", lw=1)
    b.plot(
        ix - 0.19,
        medians(u[deep], g),
        marker="x",
        ls="none",
        color=CLAY,
        label="Fixed shift",
        ms=7,
        mew=1.9,
    )
    b.plot(
        ix + 0.19,
        medians(w[deep], g),
        marker="D",
        ls="none",
        mfc="white",
        color=BLUE,
        label="Fixed extra light",
        ms=5,
        mew=1.6,
    )
    b.errorbar(ix, obs, yerr=err, fmt="o", ms=5, capsize=3, color=INK, label="Gaia")
    b.set(
        xticks=ix,
        xlim=(0.4, 11.6),
        ylim=(-18, 18),
        ylabel="Position relative to bright track (mas)",
        xlabel="Deep visit group in time order",
    )
    b.legend(
        loc="upper left", ncol=3, frameon=False, fontsize=9, handletextpad=0.3, columnspacing=1.0
    )
    sub(c, "Lower contrast means a wider image  ·  Hubble sampled a different year")
    sub(d, "Same pair as in C  ·  the phase measures asymmetry, not position")
    loc = np.array([1 + list(v).index(k) for k in np.unique(visits(x[:, 0])[j])])
    for q, r, trial, unc, zero, lab in [
        (c, vis[:, 1], near, sig, 1.0, "Relative contrast"),
        (d, skew, alt, 0.02, 0.0, "Asymmetry (radians)"),
    ]:
        q.axhline(zero, ls=":", color=GRAY, lw=1.3)
        q.plot(loc + 0.13, medians(trial, days), "x", color=CLAY, ms=7, mew=2, label="191 mas pair")
        q.errorbar(
            loc - 0.09,
            medians(r, days),
            yerr=unc,
            fmt="o",
            ms=5,
            capsize=3,
            color=BLUE,
            label="Gaia",
        )
        q.set(ylabel=lab, xlabel="Deep visit group in time order", xticks=loc)
    c.axhline(center[1], c=BLUE, ls="--", lw=1.1, xmax=0.724)
    c.axvline(9.83, c="#ccd6da")
    c.text(11.23, 1.041, "Hubble 2009", ha="center", fontsize=9, color=VIOLET)
    c.set(
        xticks=[*loc, 10.7, 11.8],
        xticklabels=[*map(str, loc), "V", "I"],
        xlim=(0.4, 12.5),
        ylim=(0.58, 1.085),
    )
    for i in range(2):
        mid, lo, hi = pc[i, :, 1]
        c.errorbar(
            10.7 + i * 1.1,
            mid,
            yerr=[[mid - lo], [hi - mid]],
            fmt="s",
            color=VIOLET,
            capsize=4,
            ms=5,
        )
    c.text(0.85, 0.618, "Dotted line = point source", fontsize=9, color=GRAY)
    d.set(xlim=(0.4, 9.6), ylim=(-0.28, 0.23))
    d.legend(loc="lower left", ncol=2, frameon=False, fontsize=9, handletextpad=0.3)
    fig.text(
        0.037,
        0.048,
        "B shows day medians against the bright-star track. C and D use 25 crossings in eight groups with usable images. Bars show adopted scatter or Hubble sensitivity ranges.",
        fontsize=9.4,
        color=GRAY,
    )
    fig.text(
        0.037,
        0.022,
        "Gaia DR4 / DPAC · Marquart (2026) image templates · HST WFPC2 programme 12000 · A milliarcsecond (mas) spans 1.4 AU at the adopted distance.",
        fontsize=9.4,
        color=GRAY,
    )
    fig.savefig(path, dpi=170, facecolor="white")
    plt.close(fig)
