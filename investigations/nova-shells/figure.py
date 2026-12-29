"""Rebuild the two-nova figure entirely from the reduced evidence."""

import csv

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from archive import DAY0, HST
from hubble import fit, growth, weights
from spectra import profiles, transfer
from verify import objects

INK = "#172c43"
BLUE = "#165693"
GAS = "#007c72"
RUST = "#bb5124"
GREY = "#516479"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#aab8c4",
        "xtick.color": GREY,
        "ytick.color": GREY,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.titlecolor": INK,
        "axes.titleweight": "bold",
        "axes.titlesize": 12,
        "axes.titlepad": 10,
        "axes.labelpad": 5,
        "legend.frameon": False,
        "legend.fontsize": 9,
    }
)


def sky(ax, stack, title):
    a = stack[0]
    r = 20.5 * 39.62
    ax.imshow(
        np.sqrt(np.clip(a / a.max(), 0, 1)),
        origin="lower",
        cmap="magma",
        vmin=0,
        vmax=1,
        extent=(-r, r, -r, r),
        interpolation="nearest",
    )
    ax.set(xlim=(-510, 510), ylim=(-510, 510))
    ax.set_title(title, loc="left")
    ax.set_axis_off()
    ax.plot([-437, -237], [-428] * 2, c="white", lw=2)
    ax.text(-437, -378, "0.2″", c="white", size=10)
    ax.text(-437, 380, "N ↑    E ←", c="white", weight="bold", size=9)
    ax.text(435, -428, "[O III]", ha="right", c="white")


def axes(ax, title):
    ax.set_title(title, loc="left")
    ax.grid(axis="y", c="#e1e6ed", lw=0.8)
    ax.set_axisbelow(True)


def dilation(ax, k, d, z, tab, title):
    axes(ax, title)
    m = d["main"]
    g = growth(fit(d, m, z[k + "502"])[0], d["age"][m], weights(d["day"][m]))
    ax.axvspan(0.4, 1.5, facecolor="#edf3fa", zorder=-2)
    ax.axvline(1, ls=":", color=GREY, lw=1)
    ax.axhline(g[0], lw=1.8, color=RUST, ls="--")
    x, y, lo, hi, main = tab[:, [0, 1, 2, 3, 4]].T
    ax.plot([min(x), max(x)], [min(x), max(x)], color=GAS, lw=2.2)
    for include in [True, False]:
        keep = (main == 1) == include
        ax.errorbar(
            x[keep],
            y[keep],
            yerr=np.array([y - lo, hi - y])[:, keep],
            linestyle="none",
            mec=BLUE,
            mfc=BLUE if include else "white",
            ms=4.4,
            marker="o",
            mew=1,
            ecolor="#6d97bb",
            alpha=0.92,
            lw=0.9,
            capsize=1.5,
            zorder=3,
        )
    ax.set(
        xlim=(0.26, 2.1),
        ylim=(0.18, 2.32),
        xticks=[0.4, 0.7, 1, 1.25, 1.5, 1.75, 2],
        xticklabels=["0.4", "0.7", "1", "1.25", "1.5", "1.75", "2"],
        yticks=[0.5, 1, 1.5, 2],
        xlabel="Age relative to the Hubble image",
        ylabel="Size relative to Hubble",
    )
    ax.text(0.40, 2.10, "Primary interval", size=9, color=GREY)
    ax.text(2.04, g[0] - 0.15, "Best fixed size", ha="right", color=RUST, size=9)
    ax.text(
        2.04,
        0.36,
        f"{int(sum(main))} primary  /  {len(main)} shown",
        size=9,
        color=GREY,
        ha="right",
    )


def direction(ax, tab):
    axes(ax, "C   A larger shell can look more stellar")
    x = tab[:, 5]
    y = tab[:, 6]
    angle = tab[:, 7]
    chosen = abs((angle + 48 + 90) % 180 - 90) < 3
    assert chosen.sum() == 4
    ax.scatter(x, y, s=13, color="#92afc9", alpha=0.65, label="Other angles")
    ax.plot(x[chosen], y[chosen], "o", c=BLUE, ms=6, label="132° ± 3°")
    dates = np.rint(tab[chosen, 0] * (HST["sgr"] - DAY0["sgr"])).astype(int)
    for i, (a, b, day) in enumerate(zip(x[chosen], y[chosen], dates, strict=True)):
        ax.annotate(
            f"Day {day:,}",
            (a, b),
            xytext=(8, 5) if i < 3 else (-4, -16),
            ha="left" if i < 3 else "right",
            textcoords="offset points",
            color=BLUE,
            size=9,
        )
    ax.set(
        xlim=(132, 364),
        ylim=(0.08, 0.57),
        xlabel="Gaia ring fit · radius (mas)",
        ylabel="Mismatch to a single star",
    )
    ax.legend(loc="lower left", borderpad=0.2, handletextpad=0.3)


def followup(ax, z):
    axes(ax, "F   The oxygen spectrum tests growth")
    p = profiles(z["wave"], z["strip"], z["dq"])
    stack = z["del502"]
    x, q, point = transfer(p[0], stack)
    sel = (x >= 0.85) & (x <= 1.25)
    base = np.sqrt(q.mean((1, 2)))
    limits = np.sqrt(q.mean(1))
    ax.fill_between(x[sel], limits.min(1)[sel], limits.max(1)[sel], color="#dce6f2")
    ax.plot(x[sel], base[sel], color=BLUE, lw=2)
    _, flexible = transfer(p[0], stack, core=True)
    ax.plot(x[sel], flexible[sel], c="#7b367c", lw=1.8, ls=":")
    ax.text(1.239, 0.009, "+ central emission", ha="right", color="#7b367c", size=9)
    ax.axvline(1, ymax=0.825, c=RUST, ls="--", lw=1.7)
    ax.axvline(1.128, ymax=0.825, c=GAS, lw=1.7)
    ax.text(0.991, 0.074, "Fixed", ha="right", color=RUST, fontsize=9)
    ax.text(1.139, 0.074, "Growth", color=GAS, fontsize=9)
    ax.text(
        0.86,
        0.088,
        f"Unresolved source above plot ({np.sqrt(point.mean()):.3f})",
        size=9,
        color=GREY,
    )
    ax.set(
        xlim=(0.85, 1.25),
        ylim=(0, 0.096),
        xlabel="Trial size relative to Hubble · March 2017",
        ylabel="Profile error (lower is better)",
        xticks=[0.9, 1, 1.128, 1.2],
        xticklabels=["0.9", "1", "1.128", "1.2"],
    )


def draw():
    with open("sizes.csv", encoding="ascii") as f:
        rows = list(csv.DictReader(f))
    fig = plt.figure(figsize=(15, 9), facecolor="white")
    grid = fig.add_gridspec(
        2,
        3,
        left=0.038,
        right=0.985,
        top=0.814,
        bottom=0.13,
        width_ratios=[0.79, 1.44, 1.21],
        wspace=0.29,
        hspace=0.49,
    )
    fig.text(
        0.039,
        0.942,
        "The changing light of two nova shells, one scan at a time",
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.04,
        0.904,
        "Each Gaia crossing measures a slice of the sky. If the gas coasts outward, doubling its age should double its apparent size.",
        size=12,
        color=GREY,
    )
    handles = [
        Line2D([], [], color=GAS, lw=2.4, label="Growth in proportion to age"),
        Line2D([], [], color=RUST, lw=2, ls="--", label="Stationary shell"),
        Line2D([], [], color=BLUE, marker="o", ls="none", ms=5, label="Gaia · primary"),
        Line2D(
            [],
            [],
            mec=BLUE,
            mfc="white",
            marker="o",
            ls="none",
            ms=5,
            label="Additional Gaia crossings",
        ),
    ]
    fig.legend(
        handles=handles,
        bbox_to_anchor=(0.987, 0.894),
        loc="upper right",
        ncol=4,
        fontsize=10,
    )
    with np.load("packet.npz") as z:
        for i, k in enumerate(("sgr", "del")):
            d, _ = objects(z, k)
            tab = np.array(
                [
                    [
                        float(row[c])
                        for c in [
                            "age_ratio",
                            "scale502",
                            "low",
                            "high",
                            "primary",
                            "ring_mas",
                            "point_error",
                            "pa_deg",
                        ]
                    ]
                    for row in rows
                    if row["field"] == k and row["scale502"]
                ]
            )
            sky(
                fig.add_subplot(grid[i, 0]),
                z[k + "502"],
                ["A   V5668 Sgr · 2017", "D   V339 Del · 2016"][i],
            )
            dilation(
                fig.add_subplot(grid[i, 1]),
                k,
                d,
                z,
                tab,
                ["B   Sagittarius · 2015 eruption", "E   Delphinus · 2013 eruption"][i],
            )
            ax = fig.add_subplot(grid[i, 2])
            if not i:
                direction(ax, tab)
            else:
                followup(ax, z)
    fig.text(
        0.04,
        0.047,
        "A, D   HST/WFC3 · square-root stretch per field.     B, E   Bars span two line images and perturbed stellar widths.     F   Shading spans four stellar calibrations.",
        color=GREY,
        size=10,
    )
    fig.savefig("shells.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw()
