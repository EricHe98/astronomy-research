"""Render the cross-line evidence and limiting alternatives from the bundled data."""

from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Ellipse
from profiles import packet, location, overlap, speeds, NIGHTS
from jet import data, LINES, C_KMS, GAMMA

ROOT = Path(__file__).resolve().parent
ink = "#172E44"
soft = "#455F71"
blue = "#006EAA"
rust = "#BD4934"
gray = "#90A3AB"
gold = "#AA6A10"
green = "#00806D"
palette = [blue, rust, "#69488A"]
dates = ["13 May", "20 June", "21 June"]
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": ink,
        "axes.labelcolor": soft,
        "xtick.color": soft,
        "ytick.color": soft,
        "axes.edgecolor": "#AEC2CE",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
    }
)


def heading(fig, x, y, label, title):
    fig.text(
        x,
        y,
        label,
        color="white",
        fontweight="bold",
        fontsize=10,
        bbox={"facecolor": ink, "edgecolor": "none", "pad": 3},
    )
    fig.text(x + 0.025, y, title, fontsize=12, fontweight="bold")


def draw():
    with np.load(ROOT / "spectra.npz") as f:
        a = dict(f)
    packs = [[packet(a, t, j) for j in range(4)] for t in NIGHTS]
    fig = plt.figure(figsize=(13, 10.3), facecolor="white")
    fig.text(
        0.054,
        0.949,
        "SS 433   /   Two views of a shift in the jets",
        weight="bold",
        fontsize=20,
    )
    fig.text(
        0.054,
        0.918,
        "ESO Very Large Telescope  ·  X-shooter  ·  2018      /      Visible and infrared light agree on the shift. Inferring a speed requires opposite, equally fast jets.",
        color=soft,
        fontsize=11,
    )
    heading(fig, 0.056, 0.864, "A", "How to read a pair of jet lines")
    art = fig.add_axes([0.055, 0.672, 0.272, 0.165], xlim=(-1, 1), ylim=(-0.71, 0.71))
    art.axis("off")
    art.add_patch(Ellipse((0, 0), 0.22, 0.53, angle=24, color="#F3BF63"))
    art.add_patch(Circle((0, 0), 0.079, color=ink))
    for sign, col in [(-1, blue), (1, rust)]:
        art.arrow(
            0.11 * sign,
            0.05 * sign,
            0.63 * sign,
            0.282 * sign,
            width=0.023,
            head_width=0.108,
            head_length=0.119,
            color=col,
        )
    art.text(-0.93, -0.62, "Toward us", weight="bold", color=blue, fontsize=10)
    art.text(0.49, 0.52, "Away", weight="bold", color=rust, fontsize=10)
    art.text(-0.94, 0.55, "Twin outflows", fontsize=11, weight="bold")
    art.text(-0.94, 0.37, "Side view · schematic", color=soft, fontsize=9)
    art.text(0.18, -0.47, "Light to Earth", fontsize=9, color=soft)
    art.annotate(
        "",
        xy=(0.1, -0.63),
        xytext=(0.1, -0.2),
        arrowprops=dict(arrowstyle="->", color=soft),
    )
    fig.text(
        0.055,
        0.644,
        "A tilt moves the two peaks apart or together.\nA change in speed also moves their midpoint.",
        fontsize=10,
        color=soft,
        linespacing=1.5,
    )
    heading(
        fig,
        0.369,
        0.864,
        "B",
        "Visible hydrogen   /   Two peaks move far from stationary lines",
    )
    for i, t in enumerate(NIGHTS[:2]):
        ax = fig.add_axes([0.389, 0.747 - i * 0.094, 0.561, 0.078])
        x, y, g, _, _ = data(a, t, "VIS")
        ax.plot(x, y, color="#A7B4BB", lw=0.8)
        for j, col in enumerate([blue, rust]):
            v, f, ref, m, w, b = packs[i][j]
            ax.plot(w, np.where(m, f, np.nan), lw=1.65, color=col)
            peak = LINES["Ha"] * (1 + location(packs[i][j]) / C_KMS)
            ax.annotate(
                f"{peak:.1f}",
                (peak, 0.61 if i == 0 else 0.36),
                xytext=(10 if j == 0 else -12, 4),
                textcoords="offset points",
                color=col,
                ha="left" if j == 0 else "right",
                weight="bold",
                fontsize=9,
            )
        ax.text(
            0.68, 0.73, dates[i], transform=ax.transAxes, fontsize=10, weight="bold"
        )
        ax.set(xlim=(565, 800), ylim=(-0.22, 2.7 if i == 0 else 0.74))
        if not i:
            ax.tick_params(labelbottom=False)
            ax.text(658.4, 2.17, "Stationary Hα ↑", color=soft, fontsize=8.5)
        else:
            ax.set_xlabel(
                "Fitted centers (nm)   ·   separate intensity scales, gray shows other features",
                fontsize=9,
            )
    fig.text(
        0.345,
        0.739,
        "Excess / continuum",
        rotation=90,
        ha="center",
        va="center",
        fontsize=9,
    )
    heading(fig, 0.056, 0.555, "C", "Infrared peaks land near the optical predictions")
    for i, t in enumerate(NIGHTS):
        for j in range(2):
            ax = fig.add_axes([0.085 + 0.213 * j, 0.416 - 0.110 * i, 0.194, 0.091])
            v, y, ref, g, x, b = packs[i][j + 2]
            low = location(packs[i][0])
            high = location(packs[i][1])
            pred = [low, high][j]
            fixed = (GAMMA - 1) * C_KMS - (low + high) * 0.5
            ax.axvline(0, color=green, lw=1.7)
            ax.axvline(fixed, color=gold, lw=1.6, ls="--")
            ax.plot(
                v - pred, np.where(g, y / np.nanmax(y[g]), np.nan), color=ink, lw=1.25
            )
            ax.set(
                xlim=(-3400, 3400),
                ylim=(-0.21, 1.22),
                xticks=[-2500, 0, 2500],
                yticks=[0, 1],
            )
            if j:
                ax.tick_params(labelleft=False)
            else:
                ax.set_ylabel(dates[i], fontsize=9, weight="bold")
            if not i:
                ax.set_title(
                    ["Approaching jet", "Receding jet"][j],
                    fontsize=10,
                    color=[blue, rust][j],
                )
            if i != 2:
                ax.tick_params(labelbottom=False)
            ax.text(
                0.04,
                0.83,
                "Paβ" if not (i or j) else "Paα",
                transform=ax.transAxes,
                fontsize=8,
                color=soft,
            )
    fig.text(
        0.285,
        0.149,
        "Offset from visible line (c Δz, km/s)  ·  each peak scaled to 1",
        ha="center",
        fontsize=9,
    )
    fig.legend(
        [Line2D([], [], color=green, lw=2), Line2D([], [], color=gold, ls="--", lw=2)],
        ["Optical prediction", "Fixed 0.2647 c at observed splitting"],
        loc="center",
        bbox_to_anchor=(0.286, 0.109),
        frameon=False,
        ncol=2,
        fontsize=9,
    )
    heading(fig, 0.547, 0.555, "D", "No common center aligns all three pairs")
    ax = fig.add_axes([0.596, 0.227, 0.354, 0.273])
    D, opt = overlap(packs)
    D, ir = overlap(packs, 1)
    for i, (col, name) in enumerate(zip(palette, dates)):
        line = speeds(D)
        ax.plot(line, ir[i, 0], color=col, lw=2, label=name)
        p = opt[i, 0].argmax()
        ax.plot(line[p], ir[i, 0, p], "o", mec="white", ms=8, color=col)
    ax.axvline(np.sqrt(1 - GAMMA**-2), color=gold, ls="--", lw=1.4)
    ax.set(
        xlim=(0.222, 0.307),
        ylim=(0, 1.02),
        xlabel="Trial speed as a fraction of light speed",
        ylabel="Overlap of reflected infrared profiles",
    )
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E0E8EC", lw=0.7)
    ax.legend(
        loc="upper right",
        ncol=3,
        bbox_to_anchor=(1.008, 1.145),
        fontsize=9,
        frameon=False,
    )
    fig.text(
        0.551,
        0.143,
        "Dots mark the centers chosen from visible light. The peaks\ncan also shift when different gas clouds dominate each jet.",
        color=soft,
        fontsize=9.7,
        linespacing=1.45,
    )
    fig.text(
        0.055,
        0.046,
        "Retrospective comparison  /  3 of 17 nights, in two observing blocks. The planned test had only three usable blocks and missed its threshold.",
        fontsize=10.3,
        weight="bold",
    )
    fig.savefig(ROOT / "jets.png", dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    draw()
