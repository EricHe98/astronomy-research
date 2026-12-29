"""One figure from archived cross sections and polarization maps."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from verify import evidence, ROOT, TARGET, NAMES
from scaling import variables, exponent, mean_angle, split
from polar import stokes, grid, stable, project

INK = "#142e44"
TEAL = "#00796e"
GOLD = "#c05119"
PURPLE = "#795293"
GRAY = "#64798b"


def avg(y, g):
    group = np.unique(g)
    mu = np.mean(y)
    if len(group) < 2:
        return mu, np.nan
    m = np.array([np.mean(y[g != k]) for k in group])
    return mu, np.std(m) * np.sqrt(len(group) - 1)


def plotmap(ax, x, blocks, j):
    a, b, c = stokes(blocks)
    y, u, m = grid()
    r = np.hypot(u, y)
    cm = LinearSegmentedColormap.from_list(
        "polar", ["#081628", "#154260", "#267f83", "#8ad0b8", "#fff1ab", "#fffbef"]
    )
    light = np.maximum(a.real, 0)
    image = np.arcsinh(10 * light / np.percentile(light[m], 99.7))
    ax.imshow(
        image,
        cmap=cm,
        origin="lower",
        extent=[-790.125, 790.125, -790.125, 790.125],
        vmin=0,
        vmax=3.05,
    )
    ax.add_patch(Circle((0, 0), 144, color="#091426"))
    ax.scatter(0, 0, marker="+", s=32, lw=1, c="#f8f6ee")
    phi, err = mean_angle(x)[:2]
    for sign in (1, -1):
        radius = sign * np.array([165, 525])
        ax.plot(
            -radius * np.sin(np.radians(phi)),
            radius * np.cos(np.radians(phi)),
            lw=1.55,
            color="#ffffff",
            ls=(0, (3, 2)),
        )
    ax.set(xlim=(-575, 575), ylim=(-575, 575), xticks=[], yticks=[])
    ax.plot([-505, -305], [-425, -425], color="white", lw=2.3)
    ax.text(-405, -483, "0.2″", ha="center", va="center", color="white", size=10)
    ax.text(
        0.05,
        0.94,
        NAMES[j],
        transform=ax.transAxes,
        color="white",
        weight="bold",
        size=14,
        va="top",
    )
    ax.text(
        0.95,
        0.94,
        "N ↑   E ←",
        transform=ax.transAxes,
        color="white",
        size=9,
        ha="right",
        va="top",
    )
    ax.text(
        0.95,
        0.093,
        f"VLT  {b[0,0]:.0f}°\nGaia  {phi:.0f}° ± {err:.0f}°",
        transform=ax.transAxes,
        ha="right",
        va="center",
        color="white",
        size=10,
        linespacing=1.3,
    )


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#afbdc6")
    ax.tick_params(color="#a9b9c4", labelsize=9)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dfe6eb", lw=0.65)
    ax.axhline(0, color="#a1adb5", lw=0.75)


def direction(ax, x, blocks):
    style(ax)
    a = x.pa.values % 180
    _, _, y, g = variables(x)
    keep = split(x)
    for m, marker in ((keep, "o"), (~keep, "^")):
        ax.scatter(
            a[m],
            y[m] * 1000,
            marker=marker,
            c=GRAY,
            s=17 if marker == "o" else 24,
            alpha=0.5,
            lw=0,
        )
    # Both normalizations learned on the earlier two thirds of the runs.
    phi = np.linspace(0, 180, 181)
    for turn, (amp, err), c, s in zip(
        [0, 90], stable(blocks, x), [TEAL, GOLD], ["-", "--"]
    ):
        t = project(blocks, phi, turn)
        ax.plot(phi, t * amp * 1000, color=c, lw=2.2, ls=s)
    ax.set(
        xlim=(0, 180),
        ylim=(-6, 61),
        xticks=np.arange(0, 181, 30),
        ylabel="Gaia image broadening  (‰)",
        xlabel="Scan angle east of north  (degrees)",
    )
    v = stable(blocks, x)[:, 1]
    ax.text(
        0.04,
        0.95,
        f"Later error   {v[0]:.1f}  vs  {v[1]:.1f} ‰",
        color=INK,
        transform=ax.transAxes,
        va="top",
        weight="bold",
        fontsize=10,
    )


def light(ax, x):
    style(ax)
    A, F, y, g = variables(x)
    beta, err = exponent(x)[:2]
    parts = np.array_split(np.argsort(F), 7)
    mid = np.array([np.mean(F[k]) for k in parts])
    val, unc = np.array([avg(1000 * (F * y)[k], g[k]) for k in parts]).T
    assert np.isfinite(unc).all()
    for law, c, s in [(0, GOLD, "--"), (1, PURPLE, ":"), (beta, TEAL, "-")]:
        X = A * F[:, None] ** (law - 1)
        pred = F * (X @ np.linalg.lstsq(X, y, rcond=None)[0])
        ax.plot(mid, [1000 * np.mean(pred[v]) for v in parts], c=c, ls=s, lw=2.35)
    ax.errorbar(
        mid,
        val,
        unc,
        color=INK,
        fmt="o",
        ms=5.8,
        markeredgewidth=0.9,
        markeredgecolor="white",
        capsize=3.5,
        lw=1.4,
        zorder=5,
    )
    ax.text(
        0.04,
        0.95,
        f"β = {beta:.2f} ± {err:.2f}   (run scatter)",
        color=INK,
        transform=ax.transAxes,
        va="top",
        weight="bold",
        fontsize=10,
    )
    ax.set(
        xlim=(0, 1.21),
        ylim=(-1, 30),
        xticks=[0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2],
        xlabel="System brightness  (relative G flux)",
        ylabel="Wing signal  (‰ of reference light)",
    )


def main():
    _, _, _, d, _, e, _ = evidence()
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
        }
    )
    fig = plt.figure(figsize=(14, 8.8), facecolor="white")
    fig.text(
        0.035,
        0.945,
        "Two fading stars and the light around them",
        color=INK,
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.035,
        0.903,
        "Gaia traces the direction of each disk. How much of its scattered light fades with the star remains uncertain.",
        color=GRAY,
        fontsize=13,
    )
    for xx, txt in zip(
        [0.035, 0.333, 0.686],
        [
            "1    Disk in polarized light",
            "2    Does Gaia see that direction?",
            "3    Does the outer light fade?",
        ],
    ):
        fig.text(xx, 0.839, txt, weight="bold", size=13)
    for j, y in enumerate([0.51, 0.135]):
        k = TARGET[j]
        x = d[d.sid == k]
        b = e[f"blocks{j}"]
        plotmap(fig.add_axes([0.026, y, 0.213, 0.302]), x, b, j)
        direction(fig.add_axes([0.333, y, 0.26, 0.302]), x, b)
        light(fig.add_axes([0.686, y, 0.281, 0.302]), x)
    fig.text(0.035, 0.04, "VLT / SPHERE H band     – –  Gaia axis", size=9.5)

    def key(x, labels, colors, styles):
        fig.legend(
            [Line2D([], [], c=c, ls=s, lw=2.2) for c, s in zip(colors, styles)],
            labels,
            loc="center",
            bbox_to_anchor=(x, 0.045),
            ncol=len(labels),
            frameon=False,
            handlelength=2.2,
            handletextpad=0.55,
            columnspacing=1.25,
            fontsize=9.5,
        )

    fig.text(
        0.466,
        0.016,
        "●  Earlier scans       ▲  Later scans",
        ha="center",
        color=GRAY,
        fontsize=9,
    )
    key(0.466, ["Disk projection", "Disk turned 90°"], [TEAL, GOLD], ["-", "--"])
    key(
        0.825,
        ["Power fit", "Steady halo", "Uniform fade"],
        [TEAL, GOLD, PURPLE],
        ["-", "--", ":"],
    )
    fig.savefig(ROOT / "disks.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
