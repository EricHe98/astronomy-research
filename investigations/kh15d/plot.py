"""Deciding evidence, with one common velocity scale for every spectrum."""

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Ellipse, Rectangle
from verify import POON, SILVIA, WINN, V, details, dust_test, experiment, fmodel

INK = "#162f45"
TEAL = "#007e80"
RUST = "#be5021"
VIOLET = "#7160a1"
GRAY = "#607387"


def cartoon(ax):
    ax.set(xlim=(0, 10), ylim=(0, 6))
    ax.set_axis_off()
    ax.add_patch(
        Ellipse((4.7, 3.1), 5.6, 1.35, angle=12, fill=False, ls="--", lw=1.4, edgecolor="#9eafb9")
    )
    for x, y in [(1.4, 3.2), (8, 3.2)]:
        ax.add_patch(
            Rectangle((x - 0.34, 1.6), 0.68, 3.2, angle=-8, fc="#f3dfcb", ec="#97633b", lw=1)
        )
    for x, y, t, color in [(3.25, 2.6, "A", "#cd773a"), (6.1, 3.55, "B", "#d7a31c")]:
        ax.add_patch(Circle((x, y), 0.32, color=color))
        ax.text(x, y + 0.64, t, ha="center", weight="bold", color=INK)
    ax.plot([3.25, 1.5], [2.6, 4.05], color=VIOLET, lw=1.7)
    ax.annotate(
        "", (9.75, 4.05), (1.43, 4.05), arrowprops=dict(arrowstyle="->", lw=1.7, color=VIOLET)
    )
    ax.annotate("", (9.75, 2.6), (3.5, 2.6), arrowprops=dict(arrowstyle="->", lw=1.7, color=TEAL))
    ax.text(4.85, 4.94, "Light reflected by dust", ha="center", color=VIOLET)
    ax.text(5.63, 1.93, "Direct light", ha="center", color=TEAL)
    ax.text(
        5.2, 0.52, "Disk seen edge-on   ·   observer at right", ha="center", color=GRAY, fontsize=10
    )


def one_peak(y):
    from scipy.optimize import least_squares

    use = np.abs(V) <= 130

    def res(p):
        return (fmodel(p) - y)[use]

    fits = [
        least_squares(
            res,
            [0, y.max(), guess, width],
            bounds=([-np.inf, 0, -120, 3], [np.inf, np.inf, 120, 110]),
        )
        for guess, width in [(-40, 15), (20, 60), (65, 15)]
    ]
    return min(fits, key=lambda r: r.cost).x


def draw(a, path):
    plt.rcParams.update(
        {
            "font.size": 10.6,
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.edgecolor": "#a1b0bc",
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "axes.titlecolor": INK,
        }
    )
    fig = plt.figure(figsize=(14.2, 11.5), facecolor="white")
    gs = fig.add_gridspec(
        3,
        3,
        left=0.079,
        right=0.977,
        top=0.824,
        bottom=0.094,
        wspace=0.18,
        hspace=0.55,
        height_ratios=[1.12, 0.78, 0.93],
    )
    fig.text(0.079, 0.947, "KH 15D   /   Two Doppler shifts in eclipse", fontsize=24, weight="bold")
    fig.text(
        0.079,
        0.91,
        "Two copies of the absorption pattern appear on the first and last nights. The middle night has a weaker shoulder.",
        fontsize=13,
        color=GRAY,
    )
    title = ["VLT  /  14 Dec 2001", "Keck  /  10 Mar 2004", "Keck  /  12 Mar 2004"]
    d = details(a)
    _, _, fore = experiment(a, False)
    prior = fore(POON)
    for i, (key, r) in enumerate(d.items()):
        top = fig.add_subplot(gs[0, i])
        low = fig.add_subplot(gs[1, i])
        y = r["curve"]
        base = np.median(y[abs(V) > 135])
        scale = y.max() - base
        one = one_peak(y)
        for ax in (top, low):
            ax.set_xlim(-92, 124)
            ax.set_xticks([-80, -40, 0, 40, 80, 120])
            ax.grid(axis="y", color="#e4eaf0", lw=0.8)
            for v in prior[i]:
                ax.axvline(v, color=RUST, ls=(0, (2, 2)), lw=1.4, alpha=0.95)
            for v in r["fit"][2::3]:
                ax.axvline(v, color=TEAL, alpha=0.46, lw=1.0)
        top.set_title(title[i], loc="left", weight="bold", pad=10, fontsize=13)
        top.plot(V, (y - base) / scale, color=INK, lw=2)
        top.plot(V, (fmodel(one) - base) / scale, color=GRAY, ls="--", lw=1.35)
        top.plot(V, (fmodel(r["fit"]) - base) / scale, color=TEAL, lw=1.75)
        top.set_ylim(-0.68, 1.4)
        top.text(
            0.045,
            0.9,
            ["77 ± 4 km/s", "Inconclusive", "105 ± 10 km/s"][i],
            transform=top.transAxes,
            fontsize=11.2,
            weight="bold",
            color=GRAY if i == 1 else TEAL,
            bbox=dict(fc="white", ec="none", alpha=0.92, pad=1),
        )
        if not i:
            top.set_ylabel("Line match  /  peak")
            low.set_ylabel("Li region  /  continuum")
        w = np.arange(6679.0, 6715.001, 0.05)
        v = (w / 6707.8 - 1) * 299792.458
        y = np.median(a["li" + key], axis=0)
        norm = np.median(y[(abs(v) < 150) & (abs(v) > 94)])
        low.plot(v, y / norm, color="#9eabb6", lw=0.7)
        from scipy.ndimage import gaussian_filter1d

        low.plot(v, gaussian_filter1d(y, 2) / norm, color=INK, lw=1.8)
        low.set_ylim(0.21, 1.7)
        low.set_xlabel("Line-of-sight velocity  (km/s)")
        low.text(
            0.03,
            0.86,
            "Li I   6707.8 Å",
            transform=low.transAxes,
            color=GRAY,
            fontsize=10,
            bbox=dict(fc="white", ec="none", alpha=0.95),
        )
    handles = [
        Line2D([], [], color=INK, lw=2, label="Observed correlation"),
        Line2D([], [], color=TEAL, lw=2, label="Two fitted peaks"),
        Line2D([], [], color=GRAY, ls="--", label="One peak"),
        Line2D([], [], color=RUST, ls=":", lw=2, label="Direct starlight in the Poon orbit"),
    ]
    fig.legend(
        handles=handles,
        loc="center left",
        bbox_to_anchor=(0.069, 0.873),
        ncol=4,
        frameon=False,
        fontsize=11.4,
    )
    ax = fig.add_subplot(gs[2, 0])
    ax.set_title("Two paths for starlight", loc="left", fontsize=13, weight="bold")
    cartoon(ax)
    ax = fig.add_subplot(gs[2, 1:])
    ax.set_title("Can both peaks track the stars directly?", loc="left", fontsize=13, weight="bold")
    x = np.arange(3)
    _, reflect = dust_test(a, False)
    ax.scatter(
        x + 0.33,
        np.diff(reflect(30.0, 5.0)).ravel(),
        s=43,
        marker="x",
        color="#a87b18",
        linewidth=1.7,
        label="Dust model¹",
        zorder=4,
    )
    for j, (model, label, col, sym) in enumerate(
        [
            (POON, "Poon orbit", RUST, "D"),
            (WINN, "Winn orbit", VIOLET, "s"),
            (SILVIA, "Silvia & Agol", GRAY, "^"),
        ]
    ):
        ax.scatter(
            x + 0.085 * (j + 1),
            np.diff(fore(model)).ravel(),
            s=50,
            marker=sym,
            edgecolors=col,
            facecolors="white",
            linewidth=1.6,
            label=label,
            zorder=5,
        )
    for i, z in enumerate(d.values()):
        ax.errorbar(
            i - 0.04,
            z["span"],
            yerr=z["sd"][2],
            fmt="o",
            color=TEAL,
            mfc="white" if i == 1 else TEAL,
            mew=1.6,
            ms=8,
            capsize=4,
            label="Measured" if i == 0 else None,
        )
    ax.set(
        xticks=x + 0.14,
        xticklabels=["Dec 2001", "Mar 10  ·  weak", "Mar 12"],
        ylim=(10, 135),
        xlim=(-0.35, 2.55),
        ylabel="Peak separation  (km/s)",
    )
    ax.grid(axis="y", color="#e4eaf0")
    ax.legend(
        ncol=5,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.175),
        fontsize=9.25,
        frameon=False,
        columnspacing=0.9,
    )
    fig.text(
        0.079,
        0.015,
        "¹ Dust geometry chosen after seeing the split. Symbols offset horizontally for clarity. The lithium region alone cannot resolve the two components.",
        fontsize=10.1,
        color=GRAY,
    )
    fig.savefig(path, dpi=165)
    plt.close(fig)
