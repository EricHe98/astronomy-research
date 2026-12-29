"""Draw the field, common-scale image changes, angular profiles and independent checks."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from scipy.ndimage import shift

from checks import PAIRS, rotation, sample, smooth_shift
from measure import center, images, lane_profiles, outer

ink = "#152e46"
muted = "#4c6275"
teal = "#006f72"
rust = "#af401e"
gold = "#fbd477"
m = images()


def align(k):
    a = m[k]
    e, n = center(a)
    return shift(a, [-n / 0.12, e / 0.12], order=1, cval=np.nan)


plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "axes.labelcolor": ink,
        "text.color": ink,
        "axes.edgecolor": "#d0d8de",
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
f = plt.figure(figsize=(13.8, 9.65), facecolor="white")
f.text(
    0.049,
    0.951,
    "The Bat Shadow brightened along one edge",
    fontsize=24,
    weight="bold",
)
f.text(
    0.05,
    0.916,
    "EC 82   /   Serpens     •     Webb confirms the brighter strip at 2.10 µm. The predicted opposite swing of the two wings remains inconclusive.",
    fontsize=13,
    color=muted,
)
cmap = LinearSegmentedColormap.from_list(
    "ratio", ["#184bbb", "#92c6e0", "#faf8f2", "#f4af79", "#b22f12"]
)
ext = (21.66, -21.66, -21.66, 21.66)


def sector(ax, p, col, ls):
    for t in [p - 3, p + 3]:
        r = np.array([12, 18])
        ax.plot(
            r * np.sin(np.deg2rad(t)),
            r * np.cos(np.deg2rad(t)),
            color=col,
            ls=ls,
            lw=1.25,
        )
    for r in [12, 18]:
        t = np.deg2rad(np.linspace(p - 3, p + 3, 10))
        ax.plot(r * np.sin(t), r * np.cos(t), color=col, lw=1.25, ls=ls)


def caption(x, y, line):
    f.text(x, y, line, color=ink, weight="bold", fontsize=12)


for i, (title, pair) in enumerate(
    [
        ("A   Webb  /  2023", None),
        ("B   Hubble  /  2017 → 2018", PAIRS[0]),
        ("C   Webb  /  2023 → 2025", PAIRS[2]),
    ]
):
    x = 0.05 + 0.31 * i
    ax = f.add_axes([x, 0.456, 0.291, 0.416])
    caption(x, 0.881, title)
    if i == 0:
        ax.imshow(
            align("23f210m"),
            origin="lower",
            extent=ext,
            cmap="magma",
            norm=LogNorm(0.22, 8),
        )
        sector(ax, 202, gold, "-")
        for p in [190, 214]:
            sector(ax, p, "white", ":")
        ax.text(19, 18, "N ↑   E ←", color="white", weight="bold")
        ax.text(19, -15.5, "202° strip", fontsize=10.5, color=gold, weight="bold")
        ax.text(19, -18.5, "Dotted flanks", fontsize=10.5, color="white")
        ax.plot([-12, -17], [-18.8, -18.8], color="white", lw=2.3)
        ax.text(-14.5, -17.5, "5″", color="white", ha="center")
        ax.annotate(
            "EC 82",
            (0, 0),
            (-7, 6.8),
            ha="center",
            color="white",
            arrowprops={"arrowstyle": "->", "color": ink, "lw": 1.35},
            bbox={"facecolor": ink, "edgecolor": "none", "alpha": 0.9, "pad": 2},
        )
    else:
        a, b = map(align, pair)
        with np.errstate(invalid="ignore", divide="ignore"):
            im = ax.imshow(
                np.log(b / a),
                origin="lower",
                extent=ext,
                cmap=cmap,
                vmin=-0.32,
                vmax=0.32,
            )
        sector(ax, 202, ink, "-")
        ax.text(
            19,
            18,
            "1.60 → 1.64 µm" if i == 1 else "2.10 → 2.10 µm",
            weight="bold",
            color=ink,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9, "pad": 3},
        )
        if i == 2:
            ax.annotate(
                "2023 spike",
                (-2.9, -13.7),
                (17.5, -18),
                arrowprops={"arrowstyle": "->", "color": ink},
                bbox={
                    "facecolor": "white",
                    "edgecolor": "none",
                    "alpha": 0.9,
                    "pad": 2,
                },
            )
    ax.set(xticks=[], yticks=[], xlim=(21.6, -21.6), ylim=(-21.6, 21.6))
f.text(0.05, 0.425, "2.10 µm   ·   5″ spans 2,180 au", color=muted)
cb = f.colorbar(
    im,
    cax=f.add_axes([0.445, 0.429, 0.424, 0.012]),
    orientation="horizontal",
    ticks=[-0.3, -0.15, 0, 0.15, 0.3],
)
cb.ax.tick_params(labelsize=9, pad=2, length=3)
f.text(0.358, 0.425, "Dimmer", weight="bold", color="#194b9c")
f.text(0.96, 0.425, "Brighter", weight="bold", color=rust, ha="right")
f.text(
    0.657,
    0.381,
    "Log change after field normalization   ·   spikes around stars are instrumental",
    ha="center",
    fontsize=9.7,
    color=muted,
)

caption(0.05, 0.342, "D   A smooth turn misses the bright strip")
ax = f.add_axes([0.077, 0.113, 0.442, 0.207])
ang = np.arange(177, 251)
ax.axhline(0, color="#93a6b5", lw=1)
ax.axvspan(199, 205, color=gold, alpha=0.37)
for i, name, col in [(0, "Hubble", ink), (2, "Webb 2.10 µm", teal)]:
    d = outer(lane_profiles(*[m[k] for k in PAIRS[i]])[0])
    ax.plot(ang, d[ang], color=col, lw=2.2, label=name)
for model, ls, col, name in [
    (smooth_shift, "--", rust, "Smooth trough +3°"),
    (rotation, ":", "#805396", "Entire image +3°"),
]:
    ax.plot(ang, model(m["23f210m"], 3)[ang], ls=ls, color=col, lw=2, label=name)
ax.set(
    xlim=(177, 250),
    ylim=(-0.265, 0.35),
    xlabel="Sky angle from north through east (degrees)",
    ylabel="Change relative to flanks, D",
)
ax.legend(
    frameon=False,
    ncol=1,
    fontsize=8.9,
    loc="upper right",
    borderpad=0.1,
    labelspacing=0.21,
)
ax.text(202, 0.267, "202°", ha="center", weight="bold", fontsize=9.4)
caption(0.557, 0.342, "E   One of two withheld tests passed")
ax = f.add_axes([0.711, 0.113, 0.242, 0.207])
ax.axvline(0, color="#7d95a6", lw=1)
ax.axvline(0.1, color="#7d95a6", lw=1, ls="--")
ax.axhspan(-0.45, 1.45, facecolor="#edf6f5")
for y, i, label in [
    (5, 0, "Hubble"),
    (4, 2, "Webb 2.10"),
    (3, 1, "Hubble color"),
    (2, 9, "Webb color (2024)"),
    (1, 4, "Webb 1.40 → 1.62"),
    (0, 3, "Webb 3.60"),
]:
    d, rank, n, pos, passed, e, *_ = sample(m, *PAIRS[i])
    color = teal if i == 4 else rust if i == 3 else ink
    ax.errorbar(
        d,
        y,
        xerr=e,
        fmt="o",
        capsize=4,
        color=color,
        lw=1.8,
        markerfacecolor=color if i != 3 else "white",
        ms=6,
    )
    ax.text(-0.225, y, label, va="center", ha="right", fontsize=10, color=color)
    ax.text(0.438, y, f"#{rank}", va="center", ha="left", fontsize=10, color=color)
ax.set(
    ylim=(-0.55, 5.6),
    xlim=(-0.195, 0.52),
    yticks=[],
    xticks=[-0.1, 0, 0.1, 0.2, 0.3, 0.4],
    xlabel="D at 202°   ·   rank among 360 directions",
)
ax.spines["left"].set_visible(False)
f.text(
    0.05,
    0.037,
    "D = 0.23 means 26% brighter relative to the two flanks. Bars show sensitivity to systematics. The withheld test required D > 0.10, rank ≤18 and ≥4 positive slices.",
    fontsize=9.4,
    color=muted,
)
f.savefig("shadow.png", dpi=190)
