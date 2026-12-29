"""Redraw the observing lead from the unrounded replay products."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle

from assess import coords
from verify import UNIT, standard

INK = "#142d43"
TEAL = "#006865"
RUST = "#a14b2e"
GREY = "#566c7c"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": "#b1bfcc",
        "xtick.color": GREY,
        "ytick.color": GREY,
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def figure(e):
    f = plt.figure(figsize=(14, 8.6), facecolor="white")
    f.text(
        0.048,
        0.949,
        "PDS 70   /   Where did Hubble see extra red light?",
        weight="bold",
        fontsize=21,
    )
    f.text(
        0.048,
        0.909,
        "The February 2025 peak is near planet c. A broader patch also fits, so the planet’s share of the light is uncertain.",
        fontsize=12,
    )
    layout = f.add_gridspec(
        1, 4, left=0.035, right=0.965, top=0.843, bottom=0.517, wspace=0.035
    )
    angles = np.deg2rad(np.arange(-2, 360, 4))
    r = np.arange(115, 270, 10)[:, None]
    for i, label in enumerate(
        [
            "2020    ·    18 visits",
            "2024    ·    9 visits",
            "Feb 2025    ·    8 visits",
            "Mar 2025    ·    1 visit",
        ]
    ):
        a = f.add_subplot(layout[i], aspect="equal")
        a.set_title(label, fontsize=12, weight="bold", pad=7)
        a.axis("off")
        a.add_patch(Circle((0, 0), 266, color="#eef2f6"))
        z = standard(e[f"corr{max(2, i + 1)}"][i])
        im = a.pcolormesh(
            r * np.sin(angles),
            r * np.cos(angles),
            z,
            cmap="RdBu_r",
            vmin=-4,
            vmax=4,
            shading="flat",
            rasterized=True,
        )
        a.scatter([0], [0], s=75, color=INK, marker="*")
        for j, (x, y) in enumerate(coords(4)[i]):
            for col, width in [(INK, 2.4), ("white", 1.15)]:
                a.add_patch(Circle((x, y), 40, fill=False, color=col, lw=width))
            a.text(
                x * 0.395,
                y * 0.395,
                "bc"[j],
                va="center",
                ha="center",
                weight="bold",
                fontsize=13,
                color=INK,
            )
        if i == 0:
            a.text(255, 233, "N ↑", size=10)
            a.text(255, 192, "E ←", size=10)
            a.plot([-249, -149], [-244, -244], color=INK, lw=2)
            a.text(-199, -221, "100 mas", ha="center", size=9)
        a.set_xlim(273, -273)
        a.set_ylim(-273, 273)
    c = f.colorbar(
        im,
        cax=f.add_axes([0.056, 0.477, 0.235, 0.014]),
        orientation="horizontal",
        ticks=[-4, -2, 0, 2, 4],
        extend="both",
    )
    c.ax.tick_params(labelsize=9)
    f.text(
        0.32,
        0.472,
        "Annular score    /    Red marks excess light. Circles extend 40 mas from each forecast. The star is masked.",
        fontsize=10.5,
    )
    g = f.add_gridspec(
        1, 2, left=0.079, right=0.965, bottom=0.123, top=0.365, wspace=0.213
    )
    a = f.add_subplot(g[0])
    a.set_title("How bright was c?", loc="left", fontsize=14, weight="bold", pad=11)
    x = np.arange(4)
    y, s = np.array([e[f"budget{max(2, i + 1)}"][:2, 2 * i + 1] for i in x]).T * UNIT
    for mu, sig, col, label in [
        (7.3, 1.3, TEAL, "2024 high"),
        (3.1, 0.3, RUST, "2018 low"),
    ]:
        a.axhspan(mu - sig, mu + sig, color=col, alpha=0.11, lw=0)
        a.axhline(mu, color=col, lw=1, ls="--")
        a.text(3.95, mu + 0.25, label, color=col, ha="right", size=10)
    a.errorbar(x, y, s, fmt="o", ms=7, capsize=4, color=INK, lw=1.8)
    a.set(
        xticks=x,
        xticklabels=["2020", "2024", "Feb ’25", "Mar ’25"],
        xlim=(-0.4, 4.05),
        ylim=(-0.35, 13.2),
        ylabel="Point fit   (10⁻¹⁶ erg s⁻¹ cm⁻²)",
    )
    a.set_yticks([0, 3, 6, 9, 12])
    a.text(
        0.04,
        0.9,
        "February lies 2.39 combined errors above the low state",
        transform=a.transAxes,
        fontsize=10.3,
        color=INK,
    )
    a = f.add_subplot(g[1])
    a.set_title(
        "Which pattern fits February best?",
        loc="left",
        fontsize=14,
        weight="bold",
        pad=11,
    )
    gains = e["rivals"][:, :, :, 3].max(2)
    scores = np.c_[gains[:, 0], gains[:, 1:3].max(1), gains[:, 3], gains[:, 4:6].max(1)]
    ctrl = scores[e["trial3"][:, 5, 1] > 80]
    a.set_axisbelow(True)
    a.grid(axis="x", lw=0.7, color="#dde4e9")
    for j, t in enumerate(["Sky point", "Fixed point", "Sky patch", "Fixed patch"]):
        a.scatter(
            ctrl[:, j],
            j + np.linspace(-0.17, 0.17, len(ctrl)),
            s=17,
            color="#91a7b7",
            alpha=0.76,
            edgecolor="none",
        )
        color = TEAL if j % 2 == 0 else RUST
        a.scatter(scores[0, j], j, color=color, s=73, marker="D", zorder=4)
        a.text(
            scores[0, j] + 32,
            j,
            str(round(scores[0, j])),
            va="center",
            weight="bold",
            color=color,
            fontsize=10,
        )
    a.set(
        xlim=(-20, 960),
        ylim=(3.52, -0.54),
        yticks=np.arange(4),
        yticklabels=["Sky point", "Fixed point", "Sky patch", "Fixed patch"],
        xlabel="Reduction in penalized weighted residual sum",
    )
    f.text(
        0.048,
        0.027,
        "Left   /   Epochs spaced for legibility. Bars include systematics. Bands show published values.      Right   /   Diamonds mark c. Dots show 28 control angles.",
        fontsize=9.75,
        color=GREY,
    )
    f.savefig("planets.png", dpi=180)
    plt.close(f)


if __name__ == "__main__":
    with np.load("evidence.npz") as e:
        figure(e)
