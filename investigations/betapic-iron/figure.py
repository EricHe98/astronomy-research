"""Redraw from the compact spectra. Omit connecting lines across unobserved seasons."""

import io
from contextlib import redirect_stdout
from datetime import datetime, timedelta

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Ellipse
from matplotlib.ticker import MultipleLocator

import checks
import measure as m
import verify

INK = "#172e48"
TEXT = "#425a71"
GRID = "#dfe6eb"
BLUE = "#166aa4"
ORANGE = "#c8521b"
TEAL = "#097965"
PALE = "#92a9ba"
GOLD = "#ffca6b"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": TEXT,
        "xtick.color": TEXT,
        "ytick.color": TEXT,
        "axes.edgecolor": "#bac7d2",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "legend.frameon": False,
        "axes.axisbelow": True,
        "font.family": "DejaVu Sans",
    }
)


def title(ax, s):
    ax.set_title(s, loc="left", pad=11, fontsize=12, fontweight="bold", color=INK)
    ax.grid(axis="y", color=GRID, lw=0.78)


def profile(ax, h, j):
    y = h["flux"].astype(float)[:, j]
    loss = 100 * (1 - y / m.continuum(y))
    _n, _s, _z, yr, g = m.collect(h, loss)
    for mk, c, label in zip(
        m.cohorts(yr),
        [BLUE, TEAL, PALE, ORANGE],
        ["2003–10", "2013–15", None, "2024–25"],
    ):
        if label is None:
            continue
        x = m.V + m.V0
        y = g[mk].mean(axis=0)
        e = m.se(g[mk])
        ax.fill_between(x, y - e, y + e, color=c, alpha=0.14, lw=0)
        ax.plot(
            x,
            y,
            color=c,
            lw=2.2 if label != "2013–15" else 1.9,
            ls="--" if c == TEAL else "-",
            label=label,
        )
    ax.axhline(0, lw=0.8, c=PALE)
    for edge in [15.2, 25.2]:
        ax.axvline(edge, ls=":", lw=1, c=TEXT)
    ax.set(
        xlim=(11, 29.4),
        ylim=(-2.5, 18.2) if not j else (-1.8, 5.4),
        xlabel="Barycentric velocity  (km/s)",
        ylabel="Starlight removed  (%)",
    )
    ax.xaxis.set_major_locator(MultipleLocator(2))
    if not j:
        ax.legend(
            loc="upper left", ncol=1, fontsize=9, handlelength=1.6, borderaxespad=0.3
        )
    else:
        ax.text(
            0.975,
            0.96,
            "Expanded scale",
            va="top",
            ha="right",
            transform=ax.transAxes,
            fontsize=9,
            color=TEXT,
        )


def main():
    d = verify.data()
    h = m.filter_harps(d)
    fig = plt.figure(figsize=(12.8, 11.5), facecolor="white")
    gs = fig.add_gridspec(
        3,
        2,
        height_ratios=[1.04, 0.94, 0.84],
        left=0.075,
        right=0.967,
        top=0.862,
        bottom=0.072,
        hspace=0.52,
        wspace=0.235,
    )
    fig.text(
        0.075,
        0.955,
        "Beta Pictoris   /   Iron still blocks less starlight",
        size=21,
        weight="bold",
    )
    fig.text(
        0.075,
        0.923,
        "The line deepened again in 2025. Even so, all seven recent nights fell below the halfway mark.",
        fontsize=11.5,
        color=TEXT,
    )
    # Geometry only, no inference about the radius.
    sketch = fig.add_axes([0.769, 0.907, 0.202, 0.077])
    sketch.set(xlim=(0, 3), ylim=(0, 1))
    sketch.set_aspect("equal")
    sketch.axis("off")
    sketch.add_patch(Circle((0.46, 0.6), 0.24, color=GOLD))
    sketch.add_patch(Ellipse((1.44, 0.6), 0.27, 0.68, fc="#76bdc9", ec=TEAL, alpha=0.8))
    sketch.plot([0.69, 1.33], [0.6, 0.6], c=INK, lw=1.6)
    sketch.annotate(
        "",
        xy=(2.79, 0.6),
        xytext=(1.56, 0.6),
        arrowprops={"arrowstyle": "->", "color": INK, "lw": 1.2},
    )
    for pos, txt in [(0.46, "star"), (1.44, "gas"), (2.57, "to Earth")]:
        sketch.text(pos, 0.05, txt, ha="center", fontsize=8.5)
    ax = fig.add_subplot(gs[0, :])
    title(ax, "A    The strongest neutral iron line, 3859.911 Å")
    n, s, z, yr, g = m.collect(h, m.measure(h["flux"].astype(float))[:, 0])
    avg, _err = m.blocks(h, m.measure(h["flux"].astype(float))[:, 0])
    mid = 0.5 * (avg[0] + avg[1])
    for v, c, lab, ls in [
        (avg[0], BLUE, "Early", "-"),
        (mid, INK, "Halfway", "--"),
        (avg[1], TEAL, "Low", ":"),
    ]:
        ax.axhline(v, c=c, ls=ls, lw=1.4, alpha=0.8)
        ax.text(
            2026.18,
            v,
            lab,
            color=c,
            va="center",
            fontsize=9.6,
            weight="bold",
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.5},
        )
    ax.scatter(
        yr[np.searchsorted(yr, s)] + 0.83,
        z,
        c=PALE,
        s=10,
        alpha=0.55,
        edgecolors="none",
        label="HARPS night",
    )
    for i, t in enumerate(yr):
        v = z[s == t]
        a = ORANGE if t >= 2023 else INK
        ax.errorbar(
            t + 0.83,
            g[i],
            max(m.se(v), 0.74 / np.sqrt(len(v))),
            fmt="o",
            ms=5.3,
            color=a,
            capsize=2.5,
            lw=1.4,
            label="HARPS season" if not i else None,
        )
    uv = checks.independent(d, False)["UVES"]
    for i, t in enumerate(uv[3]):
        b = uv[2][uv[1] == t, 0]
        ax.errorbar(
            t + 1.08,
            b.mean(),
            max(m.se(b), 0.74 / np.sqrt(len(b))),
            fmt="D",
            mfc="white",
            mew=1.35,
            c=TEAL,
            ms=5,
            capsize=2,
            label="UVES season" if not i else None,
        )
    ax.set(
        ylim=(2.15, 9.22),
        xlim=(2001.25, 2028.15),
        xticks=np.arange(2002, 2027, 2),
        ylabel="Equivalent width  (mÅ)",
    )
    ax.legend(loc="upper left", ncol=3, fontsize=9.6)
    ax.text(
        2013.35,
        8.59,
        "Season starts in July  •  instruments shown separately",
        ha="left",
        color=TEXT,
        fontsize=9.5,
    )
    for j, t in enumerate(
        ["B    Strong line", "C    Weaker ground-state line, 3824.443 Å"]
    ):
        ax = fig.add_subplot(gs[1, j])
        title(ax, t)
        profile(ax, h, j)
    ax = fig.add_subplot(gs[2, 0])
    title(ax, "D    The seven recent nights")
    x = np.where(s >= 2023)[0]
    dates = [
        (datetime(1858, 11, 17) + timedelta(days=int(n[i]) + 1)).strftime(
            "%d %b*\n%Y" if n[i] == 60794 else "%d %b\n%Y"
        )
        for i in x
    ]
    for val, col, ls in [(avg[0], BLUE, "-"), (mid, INK, "--"), (avg[1], TEAL, ":")]:
        ax.axhline(val, ls=ls, c=col, alpha=0.8, lw=1.4)
    ax.errorbar(np.arange(7), z[x], yerr=0.74, fmt="o", ms=6, c=ORANGE, capsize=3)
    ax.set(
        xticks=np.arange(7),
        xticklabels=dates,
        ylabel="Equivalent width  (mÅ)",
        ylim=(2, 7.2),
        xlim=(-0.6, 6.6),
    )
    ax.tick_params(axis="x", labelsize=8.5)
    ax.text(
        0.03,
        0.93,
        "Equal spacing by night    *29 Apr observing night",
        transform=ax.transAxes,
        fontsize=9,
        color=TEXT,
    )
    ax = fig.add_subplot(gs[2, 1])
    title(ax, "E    Six nights with two telescopes")
    with redirect_stdout(io.StringIO()):
        pair = checks.common(d)[:, :, 0]
    for i, (a, col, name) in enumerate(
        zip(pair, [PALE, BLUE, TEAL], ["HARPS original", "HARPS reserve", "UVES"])
    ):
        ax.scatter(
            np.arange(6) + (i - 1) * 0.16,
            a,
            color=col,
            s=42,
            marker=["o", "s", "D"][i],
            label=name,
            zorder=4,
        )
    ax.set(
        xlim=(-0.5, 5.5),
        xticks=range(6),
        xticklabels=["58006", "58034", "58035", "58038", "58206", "58225"],
        ylim=(2.7, 9.1),
        ylabel="Equivalent width  (mÅ)",
        xlabel="Observing night  (MJD at 00:00 UTC before start)",
    )
    ax.tick_params(axis="x", labelsize=9)
    ax.legend(loc="upper right", fontsize=9)
    ax.annotate(
        "Sparse extraction",
        xy=(-0.16, pair[0, 0]),
        xytext=(0.65, 7.64),
        fontsize=9.5,
        arrowprops={"arrowstyle": "->", "color": TEXT},
    )
    fig.text(
        0.075,
        0.014,
        "A, D   Empirical night scatter as a floor.    B, C   Shading shows ±1 seasonal standard error.    E   Individual extractions on shared nights.",
        fontsize=9.2,
        color=TEXT,
    )
    fig.savefig("iron.png", dpi=185, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
