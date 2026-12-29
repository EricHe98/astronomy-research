"""Regenerate the evidence figure from compact, native-pixel extracts."""

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Polygon

from history import pool, sampling, summary
from mapping import SEPT, VISITS, difference, gradient, prediction
from ratio import FE, data, moments, rebin
from spatial import setup
from test import assemble, estimate, nightly

INK = "#192d41"
SUB = "#435b6b"
GRAY = "#9eacb6"
OLD = "#ae480d"
NEW = "#006e83"
COLS = [OLD, NEW]
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#a5b5bf",
        "axes.labelcolor": SUB,
        "xtick.color": SUB,
        "ytick.color": SUB,
        "axes.titlesize": 13,
        "axes.titlecolor": INK,
        "text.color": INK,
        "axes.titleweight": "bold",
        "axes.titlepad": 12,
        "legend.frameon": False,
        "legend.fontsize": 9.3,
        "axes.axisbelow": True,
    }
)


def diagram(ax, a):
    ax.set_title("A    Where Hubble looked", loc="left")
    ax.set(aspect="equal", xlim=(-129, 129), ylim=(-95, 95))
    ax.axis("off")
    ax.add_patch(Circle((0, 0), 67, fc="#fdf2dc", ec="#d8a962", lw=0.9, ls="--"))
    ax.add_patch(Circle((0, 0), 21, fc="#f3c06b", ec="#ca8635"))
    for n, color in zip(SEPT, COLS, strict=True):
        for r in [-50, 0, 50]:
            row = a[(a.visit == n) & (a.mas == r)].iloc[0]
            c = np.array([-row.east, row.north])
            angle = np.deg2rad(row.pa)
            u = np.array([-np.sin(angle), np.cos(angle)])
            v = np.array([-u[1], u[0]])
            pts = np.array(
                [
                    c + 50 * i * u + 15 * j * v
                    for i, j in [(-1, -1), (1, -1), (1, 1), (-1, 1)]
                ]
            )
            ax.add_patch(
                Polygon(
                    pts, fc="none", ec=color, lw=1.4, ls="-" if n == SEPT[0] else "--"
                )
            )
    ax.text(-111, 81, "N ↑   E ←", color=SUB, fontsize=10)
    ax.text(76, 44, "NW", weight="bold")
    ax.text(-100, -51, "SE", weight="bold")
    ax.plot([60, 110], [-73, -73], lw=2, c=INK)
    ax.text(85, -64, "50 mas", ha="center", fontsize=9)
    ax.text(
        0,
        -93,
        "Optical disk and UV atmosphere (schematic)",
        ha="center",
        fontsize=9,
        color=SUB,
    )


def spectra(ax, a, sp):
    ax.set_title("B    Magnesium on opposite sides", loc="left")
    for n, color in zip(SEPT, COLS, strict=True):
        for r in [50, -50]:
            i = a.index[(a.visit == n) & (a.mas == r)][0]
            v, y, _, m = sp[i, 0]
            v = v - a.dv[i]
            ok = (m == 0) & np.isfinite(y)
            ax.plot(
                v[ok],
                y[ok] / y[ok & (v >= 45) & (v <= 155)].max(),
                color=color,
                lw=1.9,
                ls="-" if r > 0 else (0, (3, 2)),
            )
    ax.set(
        xlim=(-171, 171),
        ylim=(-0.04, 1.14),
        xlabel="Velocity relative to Betelgeuse (km/s)",
        ylabel="Mg II k flux / red peak",
    )
    ax.text(-116, 1.046, "Blue peak", ha="center", fontsize=9)
    ax.text(103, 1.046, "Red peak", ha="center", fontsize=9)
    ax.legend(
        handles=[
            Line2D([], [], color=INK, lw=1.7, ls=sty, label=name)
            for name, sty in [("NW", "-"), ("SE", "--")]
        ],
        loc="center",
        bbox_to_anchor=(0.51, 0.66),
    )
    ax.grid(axis="y", color="#e4e9ed")


def across(ax, a, err, field):
    iron = field == "iron"
    title = "C    Four iron lines" if iron else "D    Magnesium k peaks"
    ax.set_title(title, loc="left")
    ax.axhline(0, c=GRAY, ls=":", lw=1)
    for j, (n, color) in enumerate(zip(SEPT, COLS, strict=True)):
        g = a[(a.visit == n) & (a.mas.abs() <= 75)].sort_values("mas")
        ax.errorbar(
            g.mas,
            g[field],
            yerr=err.loc[n, field].reindex(g.mas).values,
            fmt="o-" if not j else "s-",
            color=color,
            ms=5.1,
            lw=1.9,
            elinewidth=1,
            capsize=2.8,
            label="2019" if not j else "2025",
        )
    for x in [-50, 50]:
        ax.axvline(x, c=GRAY, ls=":", lw=0.8, zorder=0)
    ax.set(
        xlim=(-82, 82),
        ylim=(-0.69, 0.25),
        xlabel="Slit centre (mas)     ·     SE to NW",
        ylabel="ln (blue / red)",
        xticks=[-75, -50, -25, 0, 25, 50, 75],
    )
    ax.legend(loc="lower left" if iron else "upper left", ncol=2)
    ax.text(
        0.985,
        0.04,
        "Flux noise only",
        transform=ax.transAxes,
        ha="right",
        color=SUB,
        fontsize=9,
    )


def relation(ax, a):
    ax.set_title("E    Do the two contrasts track?", loc="left")
    tab, _, _, _, _, _ = prediction(gradient(a, 50))
    for x in ["h", "v"]:
        getattr(ax, "ax" + x + "line")(0, color=GRAY, lw=1)
    ax.plot([-0.55, 0.72], [-0.55, 0.72], ls=":", color=GRAY)
    for ix, g in enumerate(
        [
            tab[~tab.index.isin(VISITS)],
            tab[tab.index.isin(VISITS[:2])],
            tab[tab.index.isin(VISITS[2:])],
        ]
    ):
        ax.scatter(
            g.nw * g.iron,
            g.nw * g.k,
            s=[25, 51, 51][ix],
            marker=["o", "o", "s"][ix],
            color=[SUB, OLD, NEW][ix],
            edgecolors="white",
            linewidths=0.5,
            alpha=0.87,
        )
    ax.set(
        xlim=(-0.5, 0.71),
        ylim=(-0.5, 0.71),
        xticks=np.arange(-0.4, 0.61, 0.2),
        xlabel="Iron contrast at ±50 mas",
        ylabel="Mg II k contrast",
    )
    ax.text(
        0.04,
        0.95,
        f"{len(tab)} clean pairs  ·  dotted diagonal = equality",
        va="top",
        transform=ax.transAxes,
        fontsize=9,
        color=SUB,
    )
    ax.text(
        0.97,
        0.045,
        "NW-facing minus SE-facing",
        transform=ax.transAxes,
        ha="right",
        color=SUB,
        fontsize=9,
    )


def historic(ax, d, s):
    ax.set_title("F    Did the long cycle repeat?", loc="left")
    m = assemble(d, s)
    z = estimate(nightly(m[m.primary]))
    q, f = sampling(d, s)
    y, e = summary(pool(q, f))
    a, t = rebin(d, s)
    h = moments(a, t).log_diff.to_numpy()[FE].mean()
    yy = np.array([3, 2, 1])
    ax.axvline(h, color=OLD, ls="--", lw=1.3)
    ax.axvline(0, color=GRAY, lw=1)
    ax.plot(
        np.r_[z["cycles"], z["contrast"]],
        yy + 0.1,
        "x",
        ms=8,
        mew=2,
        color=INK,
        label="Frozen cuts",
    )
    ax.errorbar(
        y, yy - 0.1, xerr=e, capsize=3, fmt="o", ms=5, color=NEW, label="Pooled later"
    )
    ax.set(
        xlim=(-0.23, 0.57),
        ylim=(0.1, 3.9),
        yticks=[1, 2, 3],
        yticklabels=["Combined", "Orbit −6", "Orbit −7"],
        xlabel="IUE iron contrast between phase windows (ln)",
    )
    ax.text(h - 0.015, 3.6, "Hubble strip", color=OLD, ha="right", fontsize=9)
    ax.legend(loc="lower left", ncol=2, borderpad=0, labelspacing=0.4)
    ax.grid(axis="y", color="#edf1f5")


def main():
    d, s = data()
    a, sp, fe = setup(d, s)
    err = difference(a, sp, fe)
    fig, axes = plt.subplots(3, 2, figsize=(12.1, 13))
    fig.subplots_adjust(
        top=0.862, left=0.097, right=0.963, bottom=0.084, hspace=0.53, wspace=0.30
    )
    fig.text(
        0.07,
        0.96,
        "Betelgeuse  /  The larger blue-to-red ratio changed sides",
        fontsize=20,
        weight="bold",
    )
    fig.text(
        0.07,
        0.931,
        "Nearly identical slit positions six years apart. The southeast was brighter both times, but the line shapes changed.",
        fontsize=11,
        color=SUB,
    )
    fig.text(0.07, 0.907, "●   18 September 2019", color=OLD, weight="bold")
    fig.text(0.30, 0.907, "■   22 September 2025", color=NEW, weight="bold")
    fig.text(0.57, 0.907, "A–D   Hubble STIS   ·   1 mas = 0.001 arcsec", color=SUB)
    diagram(axes[0, 0], a)
    spectra(axes[0, 1], a, sp)
    across(axes[1, 0], a, err, "iron")
    across(axes[1, 1], a, err, "k")
    relation(axes[2, 0], a)
    historic(axes[2, 1], d, s)
    fig.text(
        0.07,
        0.027,
        "E   Coloured symbols show four clean comparison scans.    F   Frozen errors undefined. Pooled bars omit one season at a time.",
        fontsize=9.5,
        color=SUB,
    )
    fig.savefig("wake.png", dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
