"""Redraw the images, projected motion and mass/light degeneracy from compact evidence."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Ellipse

from beam import map_test
from checks import peak
from motion import beta, estimate, load, refine, residual, setup, signal
from tests import split

ink = "#112E43"
grey = "#526577"
blue = "#1D628E"
teal = "#00816D"
red = "#BA4930"
gold = "#FFE37A"
purple = "#75489A"
plt.rcParams.update(
    {
        "font.size": 10,
        "font.family": "DejaVu Sans",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": grey,
        "ytick.color": grey,
        "axes.edgecolor": "#B7C4C9",
        "legend.frameon": False,
    }
)


def sky(ax, n, t):
    data = map_test(n, t)
    px = data["pixel"]
    e0, n0 = data["primary"][1:3]
    # Crop a primary-centered half arcsecond. Use the same linear noise scale.
    radius = len(data["image"]) * px / 2
    ax.imshow(
        data["image"] / data["noise"],
        origin="lower",
        extent=(radius - e0, -radius - e0, -radius - n0, radius - n0),
        vmin=-2.8,
        vmax=10,
        cmap="magma",
        interpolation="nearest",
    )
    for e, d in data["expected"]:
        ax.add_patch(Circle((e, d), 36, fill=False, ec="#55F9F2", lw=1.35))
    major, minor, angle = data["beam"]
    ax.add_patch(
        Ellipse((196, -190), minor, major, angle=angle, fc="none", ec="w", lw=0.9)
    )
    ax.plot([-105, -205], [-190, -190], color="white", lw=2.3)
    ax.text(-155, -170, "100 mas", color="w", ha="center", fontsize=9)
    ax.text(223, 204, "N ↑    E ←", color="white", fontsize=9)
    ax.text(
        0,
        -93,
        "Varda" if n == 174567 else "Salacia",
        ha="center",
        color="white",
        fontsize=10,
        weight="bold",
    )
    if n == 174567:
        ax.text(
            -98, 156, "Ilmarë", color="white", ha="center", fontsize=10, weight="bold"
        )
    else:
        ax.text(0, 155, "Two Actaea positions", color="white", ha="center", fontsize=9)
    ax.set(xlim=(250, -250), ylim=(-250, 250), xticks=[], yticks=[])
    ax.set_axis_off()


def plots(ax, c, n, t):
    a = load(n)
    D, x, y = setup(a, n, refine(t, n)[0])
    b = beta(n)
    B, rms, errors = estimate(D, x, y, b)
    u = split(a)
    corrected = np.sign(x) * (errors + signal(x, B, b, 55))
    scatter = np.maximum(rms, a["scatter"] / np.sqrt(a["n"]))
    for use, color, m in [(u, blue, "o"), (~u, red, "D")]:
        ax.errorbar(
            abs(x[use]),
            corrected[use],
            yerr=scatter[use],
            color=color,
            fmt=m,
            ms=4.8,
            markeredgewidth=0.55,
            markeredgecolor="white",
            ecolor=color + "75",
            elinewidth=0.95,
            zorder=3,
        )
    grid = np.linspace(0, max(abs(x)), 400)
    ax.axhline(0, lw=1, c="#93A5AD")
    ax.plot(grid, signal(grid, 0, b, 55), c=grey, ls=":", lw=2.2)
    ax.plot(grid, signal(grid, B, b, 55), c=teal, lw=2.3, zorder=4)
    bh, rh, _ = estimate(D, x, y - peak(x, b), 0)
    ax.plot(grid, peak(grid, b) - bh * grid, c=purple, lw=1.8, ls="--", zorder=4)
    ax.set(
        xlim=(-4, 165),
        ylim=(-14, 14),
        xticks=np.arange(0, 161, 40),
        ylabel="Shift toward moon (mas)",
    )
    ax.text(
        0.04,
        0.92,
        f"{sum(u)} early   /   {sum(~u)} reserved",
        transform=ax.transAxes,
        fontsize=9,
        color=grey,
    )
    # Refit the six columns for every mass, response and width (unlike the central panels).
    width = np.arange(20, 161)
    v = residual(D, x)
    m = np.linspace(0, 0.18, 361)
    q = residual(D, y[:, None] - signal(x[:, None], 0, b, width))
    score = (
        np.mean((q[:, None, :] + m[None, :, None] * v[:, None, None]) ** 2, axis=0)
        ** 0.5
    )
    holl = residual(D, y - peak(x, b))
    rhs = np.mean((holl[:, None] + m * v[:, None]) ** 2, axis=0) ** 0.5
    c.plot(m * 100, score[:, 35], color=teal, lw=2)
    c.plot(m * 100, rhs, color=purple, lw=1.8, ls="--")
    c.plot(m * 100, score.min(axis=1), color=ink, lw=2.1)
    for z, w, color in [(B, rms, teal), (bh, rh, purple)]:
        c.scatter(z * 100, w, c=color, s=42, edgecolor="white", zorder=4)
    for val in [0.11, 0.16] if n == 174567 else [0.044, 0.10]:
        c.axvline(
            100 * val / (1 + val), color="#A58241", lw=1, ls=(0, (3, 3)), zorder=0
        )
    c.set(
        xlim=(0, 18),
        ylim=(2.2, 7.5),
        xticks=[0, 3, 6, 9, 12, 15, 18],
        ylabel="Fit error (mas RMS)",
    )
    for a in (ax, c):
        a.grid(axis="y", color="#DEE6EB", lw=0.6)
        a.set_axisbelow(True)


def main():
    t = np.loadtxt("relative.csv", delimiter=",", skiprows=1)
    fig = plt.figure(figsize=(14.6, 8.8))
    fig.text(
        0.051,
        0.941,
        "How much of Varda’s wobble comes from its moon?",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.052,
        0.899,
        "Gaia sees the position change as Ilmarë moves. Different treatments of the moon’s light fit almost equally well.",
        fontsize=13,
        color=grey,
    )
    gs = fig.add_gridspec(
        2,
        3,
        width_ratios=[1, 1.48, 1.18],
        left=0.049,
        right=0.975,
        top=0.817,
        bottom=0.156,
        wspace=0.29,
        hspace=0.35,
    )
    labels = [
        [
            "A    Varda  ·  July 2017",
            "B    Gaia  ·  orbital signal",
            "C    Ilmarë  ·  mass ambiguity",
        ],
        [
            "D    Salacia  ·  Nov 2017",
            "E    Gaia  ·  inconclusive",
            "F    Actaea  ·  sparse coverage",
        ],
    ]
    for i, n in enumerate([174567, 120347]):
        a, b, c = [fig.add_subplot(gs[i, j]) for j in range(3)]
        sky(a, n, t)
        plots(b, c, n, t)
        for ax, title in zip([a, b, c], labels[i], strict=True):
            ax.set_title(title, loc="left", weight="bold", fontsize=12, pad=10)
    a.set_xlabel("ALMA, 0.87 mm")
    b.set_xlabel("Separation along Gaia’s scan (mas)")
    c.set_xlabel("Moon’s share of system mass (%)")
    handles = [
        Line2D([0], [0], color=color, ls=style, lw=2, label=lab)
        for color, style, lab in [
            (teal, "-", "Calibrated width (55 mas)"),
            (purple, "--", "Stellar model (90 mas)"),
            (grey, ":", "Light alone (55 mas)"),
            (ink, "-", "Width free (20–160 mas)"),
            ("#A58241", "--", "Kiss et al. scenarios"),
        ]
    ]
    fig.legend(
        handles=handles,
        ncol=5,
        loc="center",
        bbox_to_anchor=(0.506, 0.066),
        columnspacing=2,
        fontsize=10.2,
    )
    fig.text(
        0.505,
        0.023,
        "ALMA  ·  rings mark predicted positions, ellipses show the beam.     Gaia  ·  blue circles are early scans, red diamonds are reserved.     Mass curves continue above the frame.",
        ha="center",
        fontsize=9.6,
        color=grey,
    )
    fig.savefig(Path("moons.png"), dpi=175, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
