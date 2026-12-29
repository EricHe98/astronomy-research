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
    scatter = np.maximum(rms, a["scatter"] / np.sqrt(a["nclean"]))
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


def shadow():
    """Keep the one-event inference visually separate from the locked search."""
    from occultation import KM, SITES, analyse, norm

    vec, v, yrs, plane, shape, cases, _rms, _pds, ledger, err = analyse()
    # Fix the raster coordinates at sub-pixel precision across math libraries.
    # Scores and uncertainty estimates use the original unrounded inputs.
    vec, v, yrs, plane, shape, cases = [
        np.round(z, 4) for z in (vec, v, yrs, plane, shape, cases)
    ]
    err = round(err, 6)
    ledger = [(*row[:3], np.round(row[3], 4)) for row in ledger]
    fig = plt.figure(figsize=(15.7, 6.75))
    fig.text(
        0.05,
        0.919,
        "Varda’s shadow gives us a place to measure from",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.051,
        0.864,
        "10 September 2018    /    Five observers saw the same star go dark. Gaia puts the system’s balance point toward the moon.",
        fontsize=12.5,
        color=grey,
    )
    gs = fig.add_gridspec(
        1,
        3,
        left=0.055,
        right=0.971,
        top=0.718,
        bottom=0.228,
        wspace=0.36,
        width_ratios=[1.01, 1.03, 0.84],
    )
    a, b, d = [fig.add_subplot(gs[i]) for i in range(3)]
    for x, t in [
        (0.047, "A    Where was Varda?"),
        (0.364, "B    Where was the balance point?"),
        (0.712, "C    Could the orbit fit be off?"),
    ]:
        fig.text(x, 0.771, t, fontsize=13.4, weight="bold")
    x, y, major, f, pa = shape

    def outline(ax, scale):
        ax.add_patch(
            Ellipse(
                [0, 0],
                2 * major / scale,
                2 * major * (1 - f) / scale,
                angle=-pa,
                facecolor="#e5f1f5",
                edgecolor=blue,
                lw=1.3,
                zorder=0,
            )
        )
        ax.set_aspect("equal")
        ax.axhline(0, color="#cbdbe0", lw=0.7, zorder=-2)
        ax.axvline(0, color="#cbdbe0", lw=0.7, zorder=-2)

    outline(a, 1)
    for j, pair in enumerate((plane - [x, y]).reshape(-1, 2, 2)):
        a.plot(*pair.T, c=teal, lw=1.65)
        a.scatter(
            *pair.T, s=29, color=ink, edgecolors="white", linewidths=0.6, zorder=3
        )
        for pt, sg in zip(pair, SITES[j, 9:]):
            a.add_patch(Circle(pt, sg * 10.86, facecolor="none", edgecolor=ink, lw=0.6))
    a.scatter(0, 0, c=ink, s=100, marker="+")
    a.text(
        0,
        60,
        "Varda",
        ha="center",
        fontsize=11,
        weight="bold",
        color=ink,
        bbox={"facecolor": "#e5f1f5", "edgecolor": "none", "pad": 2},
    )
    a.text(420, 401, "N ↑   E ←", ha="left", color=grey)
    a.set(
        xlim=(460, -460),
        ylim=(-460, 460),
        xlabel="East of fitted center  (km)",
        ylabel="North  (km)",
    )
    a.set_xticks([-400, -200, 0, 200, 400])
    outline(b, KM)
    direction = vec / norm(vec)
    b.annotate(
        "",
        xy=direction * 24.2,
        xytext=(0, 0),
        arrowprops={"arrowstyle": "->", "color": grey, "lw": 1.35},
    )
    b.text(-10.8, 23, "To Ilmarë", ha="center", color=grey, fontsize=10)
    b.scatter(0, 0, s=85, marker="+", color=ink, zorder=4)
    b.text(0.6, -2.5, "Shadow center", ha="center", color=grey)
    b.set(
        xlim=(18, -19),
        ylim=(-12, 25),
        xlabel="East  (milliarcseconds)",
        ylabel="North  (milliarcseconds)",
    )
    cov = np.cov(yrs[:, 2:4].T, ddof=0) * (len(yrs) - 1) + 4 * np.eye(2)
    vals, V = np.linalg.eigh(cov)
    b.add_patch(
        Ellipse(
            v[2:4],
            *2 * np.sqrt(vals),
            angle=np.rad2deg(np.arctan2(*V[:, 0][::-1])),
            edgecolor=teal,
            facecolor="#cceae3",
            lw=1.3,
            alpha=0.85,
        )
    )
    b.scatter(*v[2:4], s=72, color=teal, edgecolor="white", zorder=6)
    for j, (value, label, at, col) in enumerate(
        [
            (cases[0, 0], f"{100 * cases[0,0]:.1f}%", (13, 4.4), red),
            (v[0], f"{100 * v[0]:.1f}%  fit", (13, 10.7), teal),
            (cases[1, 0], f"{100 * cases[1,0]:.1f}%", (13, 16.2), red),
            (cases[3, 0], "13.8%", (13, 20.9), red),
        ]
    ):
        pos = v[2:4] if j == 1 else value * vec
        if j != 1:
            b.scatter(
                *pos,
                s=48,
                marker="D",
                color="white",
                edgecolors=red,
                linewidths=1.4,
                zorder=5,
            )
        b.annotate(
            label,
            xy=pos,
            xytext=at,
            color=col,
            ha="left",
            va="center",
            fontsize=10,
            weight="bold",
            arrowprops={"arrowstyle": "-", "color": col, "shrinkB": 6, "lw": 0.8},
        )
    zz = [r for r in ledger if r[2] == "primary"]
    names = ["2002 GZ32", "Chariklo I", "Chariklo II", "Bienor", "2002 MS4", "2003 VS2"]
    d.set_yticks(range(7), names + ["Varda"])
    d.set(
        xlim=(0, 15.5), ylim=(-0.65, 6.8), xlabel="Distance from shadow center  (mas)"
    )
    d.set_xticks([0, 3, 6, 9, 12, 15])
    d.grid(axis="x", color="#dce5e8", lw=0.8)
    for j, (_, _, _, pair) in enumerate(zz):
        d.plot(pair[:, 2], [j, j], lw=1.1, color=grey)
        d.scatter(pair[0, 2], j, s=32, c=ink, zorder=4)
        d.scatter(pair[1, 2], j, s=52, marker="|", c=red, zorder=5)
    d.errorbar(
        norm(v[2:4]),
        6,
        xerr=err * norm(vec),
        fmt="o",
        color=teal,
        capsize=4,
        ms=8,
        elinewidth=1.8,
    )
    d.axhline(5.53, color="#c3d3d8", lw=0.9)
    d.text(4, 3.2, "●  Orbit only", color=ink, fontsize=10)
    d.text(4, 2.6, "│  Allow a moon-like wobble", color=red, fontsize=10)
    d.text(
        4,
        1.35,
        "Two visits to Chariklo\ncount as one body.",
        color=grey,
        fontsize=10,
        linespacing=1.5,
    )
    fig.text(
        0.05,
        0.086,
        "Diamonds show where the balance point would lie for three assumed mass shares. The oval and bar include year-to-year scatter and a 2 mas allowance.",
        color=grey,
        fontsize=10.4,
    )
    fig.text(
        0.05,
        0.046,
        "One shadow, one epoch. The mass is suggestive. The measurement cannot distinguish a smaller moon from a particularly low-density one.",
        color=ink,
        fontsize=10.4,
        weight="bold",
    )
    fig.savefig("shadow.png", dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
    shadow()
