"""Regenerate the optical comparison figure from the offline measurements."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

from assess import pooled, scores
from obtain import SECTORS, STAR, read
from verify import packet
from waves import T0, Design, F, N, P, predict

DARK = "#122b43"
GRAY = "#53687a"
TEAL = "#006f73"
RED = "#bd4822"
LIGHT = "#d9e4e7"


def title(ax, s):
    ax.set_title(s, loc="left", fontweight="bold", pad=13, color=DARK, fontsize=13)


def orbit(ax):
    title(ax, "A    One close pass every 5.63 days")
    e = 0.509
    a = 9.16
    t = np.linspace(0, 2 * np.pi, 500)
    ax.set_aspect("equal", adjustable="datalim")
    ax.plot(a * (np.cos(t) - e), a * np.sqrt(1 - e * e) * np.sin(t), color=TEAL, lw=2)
    ax.add_patch(Circle((0, 0), 1, facecolor="#ffcb61", edgecolor="#cd8310"))
    r = a * (1 - e)
    ax.add_patch(Circle((r, 0), 0.35, color=TEAL))
    ax.annotate(
        "HAT-P-2",
        xy=(-0.8, 0.5),
        xytext=(-6.9, 2.4),
        arrowprops={"arrowstyle": "-", "color": GRAY},
        weight="bold",
    )
    ax.text(-10.9, -2.25, "Top view\ne = 0.51", color=GRAY, fontsize=10)
    ax.annotate(
        "~9 Jupiter masses",
        xy=(r + 0.35, 0.1),
        xytext=(6, 2.6),
        arrowprops={"arrowstyle": "-", "color": GRAY},
        color=TEAL,
        weight="bold",
    )
    ax.plot([0, 0], [-1, -2.1], color=GRAY, lw=0.8)
    ax.plot([r, r], [-0.45, -2.1], color=GRAY, lw=0.8)
    ax.annotate(
        "",
        xy=(r, -1.9),
        xytext=(0, -1.9),
        arrowprops={"arrowstyle": "<->", "color": GRAY},
    )
    ax.text(5.6, -2.3, "4.5 stellar radii", color=DARK, fontsize=10)
    ax.text(
        0.01,
        0.005,
        "Planet enlarged for visibility",
        transform=ax.transAxes,
        fontsize=9,
        color=GRAY,
    )
    ax.axis("off")
    ax.update_datalim([[-15, 0], [12, 0]])
    ax.set_ylim(-9.5, 9.5)


def strength(ax, curves):
    title(ax, "B    How much of Hubble’s pattern is present?")
    ax.axvline(1, ymax=0.84, lw=1.7, color=RED)
    ax.axvline(0, ymax=0.84, lw=1.5, color=GRAY, ls="--")
    sub = [SECTORS[i : i + 2] for i in range(0, 6, 2)] + [SECTORS]
    for i, idx in enumerate(sub):
        p = pooled(*scores({s: curves[s] for s in idx})[:3])
        y = 3 - i
        scale = p["scale"]
        err = p["sigma"][-1]
        col = TEAL if i < 3 else DARK
        ax.errorbar(
            scale,
            y,
            xerr=err,
            marker="o" if i < 3 else "D",
            capsize=4,
            ms=7,
            color=col,
            lw=2,
            zorder=4,
        )
        ax.text(
            0.44,
            y,
            f"{scale:+.2f} ± {err:.2f}",
            va="center",
            color=col,
            weight="bold" if i == 3 else "normal",
        )
    ax.set_yticks([3, 2, 1, 0], ["2020", "2022", "2024", "All six"])
    ax.set_xlim(-0.45, 1.18)
    ax.set_ylim(-0.6, 4.05)
    ax.set_xticks([-0.4, 0, 0.4, 0.8, 1])
    ax.text(0, 3.6, "No signal", color=GRAY, ha="center", fontsize=10)
    ax.text(1, 3.6, "Full copy", color=RED, ha="center", fontsize=10)
    ax.set_xlabel("Scale of the predicted pair  ·  bars show one error scale")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=5)


def fold(ax, models, i):
    title(
        ax, f"{'CD'[i]}    {N[i]} cycles per orbit   ·   {1440 * P / N[i]:.1f} minutes"
    )
    n = 16
    x = (np.arange(n) + 0.5) / n
    bins = []
    for d in models:
        phi = ((d.t - T0) * F[i]) % 1
        # Compare the whole predicted pair through the exact same sampling and trends.
        signal = d.project(predict(d.t))
        pt = np.floor(phi * n).astype(int)
        bins.append(
            [[vals[pt == k].mean() for k in range(n)] for vals in [d.y, signal]]
        )
    y, expected = np.mean(bins, axis=0)
    se = np.std(bins, axis=0, ddof=1)[0] / np.sqrt(len(bins))
    ax.axhline(0, color=GRAY, lw=1.3, ls="--")
    ax.plot(
        np.r_[x[-1] - 1, x, x[0] + 1],
        np.r_[expected[-1], expected, expected[0]],
        color=RED,
        lw=2.3,
    )
    ax.errorbar(
        x,
        y,
        yerr=se,
        fmt="o",
        ms=5.5,
        mfc=TEAL,
        mec="white",
        mew=0.75,
        color=TEAL,
        lw=1.6,
        capsize=2.5,
    )
    ax.set_ylim(-46, 46)
    ax.set_xlim(0, 1)
    ax.set_yticks(np.arange(-40, 41, 20))
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xlabel("Wave phase from the reference transit")
    ax.set_ylabel("Flux change (parts per million)")
    ax.grid(axis="y", color=LIGHT, lw=0.6)
    ax.set_axisbelow(True)
    assert np.max(abs(y) + se) < 46


if __name__ == "__main__":
    data, _ = packet()
    z = read(data, STAR, SECTORS)
    models = [Design(v) for v in z.values()]
    plt.rcParams.update(
        {
            "font.size": 11,
            "font.family": "DejaVu Sans",
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.edgecolor": LIGHT,
            "axes.labelcolor": DARK,
            "text.color": DARK,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.1))
    fig.subplots_adjust(
        top=0.837, bottom=0.145, left=0.085, right=0.97, hspace=0.51, wspace=0.26
    )
    fig.text(
        0.048,
        0.94,
        "HAT-P-2   /   TESS sees little of the infrared pattern",
        size=21,
        weight="bold",
    )
    fig.text(
        0.05,
        0.894,
        "Six TESS sectors test two stellar oscillations reported by Spitzer and Hubble. The observations cover different dates and colors.",
        size=11.5,
        color=GRAY,
    )
    orbit(axes[0, 0])
    strength(axes[0, 1], z)
    for i, ax in enumerate(axes[1]):
        fold(ax, models, i)
    fig.legend(
        [
            Line2D([], [], color=TEAL, lw=0, marker="o"),
            Line2D([], [], color=RED, lw=2),
            Line2D([], [], color=GRAY, ls="--"),
        ],
        [
            "TESS  ·  mean and sector standard error",
            "Hubble waveform sampled like TESS",
            "No oscillation",
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.026),
        ncol=3,
        frameon=False,
    )
    fig.savefig("tides.png", dpi=170)
