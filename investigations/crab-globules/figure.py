"""Redraw the published contrasts from the registered cutouts and ledger."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import colors

from verify import FREE, GAS, load, restore, unpack

INK = "#152E40"
BLUE = "#176393"
GREEN = "#027964"
RUST = "#B14B27"
GREY = "#506576"
PALE = "#d9e3e9"


def style(ax, title):
    ax.set_title(title, fontsize=13.5, fontweight="bold", loc="left", pad=12)
    ax.spines[["right", "top"]].set_visible(False)
    ax.tick_params(length=3, color=GREY)
    ax.set_axisbelow(True)


def main():
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.labelcolor": INK,
            "text.color": INK,
            "xtick.color": GREY,
            "ytick.color": GREY,
            "axes.edgecolor": "#93A7B3",
            "font.family": "DejaVu Sans",
        }
    )
    d, data, _ = load()
    x, _, _ = unpack(d)
    tab = pd.read_csv("motions.csv")
    m = tab[tab.pair == "mg"].reset_index(drop=True)
    st = pd.read_csv("rates.csv").set_index("pair")
    ok = m.status == "keep"
    v = m[["east", "north"]].to_numpy()
    fig = plt.figure(figsize=(14.2, 10.5), facecolor="white")
    fig.text(
        0.052,
        0.948,
        "The Crab Nebula  /  Measuring a shadow’s speed",
        fontsize=23,
        weight="bold",
    )
    fig.text(
        0.052,
        0.915,
        "The typical shadow moves at 480 km/s on the sky. A shared flow predicts early displacements as well as individual tracks.",
        fontsize=13,
        color=GREY,
    )
    fig.text(
        0.052,
        0.86,
        "A   The same patch of sky at each date",
        fontsize=13.5,
        weight="bold",
    )
    grid = fig.add_gridspec(
        2,
        4,
        left=0.082,
        right=0.503,
        top=0.824,
        bottom=0.524,
        wspace=0.04,
        hspace=0.045,
    )
    cmap = plt.get_cmap("bone").copy()
    cmap.set_bad("#c7c7c7")
    for j, (key, title) in enumerate(
        zip("amgr", ["2003", "2013–15", "2024 green", "2024 red"], strict=True)
    ):
        sky = restore(data[key], x, data[key + "_epoch"])
        for i, n in enumerate([16, 22]):
            ax = fig.add_subplot(grid[i, j])
            z = sky[n - 1, 9:-9, 9:-9]
            ax.imshow(
                z,
                origin="lower",
                extent=[-1.975, 1.975, -1.975, 1.975],
                cmap=cmap,
                norm=colors.Normalize(*np.nanpercentile(z, [1, 97])),
                interpolation="nearest",
            )
            ax.invert_xaxis()
            ax.set_xticks([])
            ax.set_yticks([])
            ax.spines[:].set_visible(False)
            if not i:
                ax.set_title(title, fontsize=10, pad=6)
            if not j:
                ax.set_ylabel(f"CrN {n}", weight="bold", labelpad=7)
                ax.plot([1.68, 0.68], [-1.61, -1.61], color="#ffc449", lw=3)
            ax.plot([0, 0], [1.65, 1.975], color="#ffc449", lw=2)
            ax.plot([1.65, 1.975], [0, 0], color="#ffc449", lw=2)
    fig.text(
        0.082,
        0.498,
        "North up, east left. Bars are 1″. Gold ticks mark a fixed sky position.",
        fontsize=9.6,
        color=GREY,
    )
    fig.text(
        0.082,
        0.478,
        "CrN 16 moves right and down. CrN 22 changes shape with filter.",
        fontsize=9.6,
        color=GREY,
    )
    ax = fig.add_axes([0.60, 0.530, 0.36, 0.30])
    style(ax, "B   87 of 92 have tracks in green light")
    ax.set_xlim(127, -124)
    ax.set_ylim(-94, 109)
    ax.set_aspect("equal", adjustable="box")
    ax.grid(color=PALE, alpha=0.65)
    ax.set_xlabel("East of gas expansion center (arcsec)")
    ax.set_ylabel("North (arcsec)")
    ax.scatter(
        *x[~ok].T,
        s=43,
        marker="x",
        lw=1.6,
        color=RUST,
        label="5 failed matches",
        zorder=4,
    )
    ax.scatter(*x[ok].T, color=GREEN, s=8)
    ax.quiver(
        *x[ok].T,
        *(0.19 * v[ok]).T,
        angles="xy",
        scale_units="xy",
        scale=1,
        width=0.0036,
        color=GREEN,
        headwidth=3.6,
    )
    ax.scatter(0, 0, c=INK, marker="+", s=115, lw=1.6)
    for n, tx, ty in [(12, -43, 87), (16, -68, -47), (11, -97, -22)]:
        ax.annotate(
            f"{n}",
            x[n - 1],
            xytext=(tx, ty),
            fontsize=9,
            color=INK,
            arrowprops={"arrowstyle": "-", "color": GREY, "lw": 0.7},
        )
    ax.text(
        0.02, 0.94, "2014 → 2024  ×20", transform=ax.transAxes, fontsize=9, color=GREEN
    )
    ax.legend(loc="lower right", frameon=False, fontsize=9)
    ax = fig.add_axes([0.082, 0.114, 0.395, 0.285])
    style(ax, "C   Predicting an earlier displacement")
    z = tab[tab.pair == "ea"].reset_index(drop=True)
    use = (z.status == "keep") & ok
    dv = z[["east", "north"]].to_numpy()
    dt = (z.t1 - z.t0).to_numpy()
    old = d[["pmx", "pmy"]].to_numpy() * 1000
    coast_drift = FREE * x + np.mean(v[ok] - FREE * x[ok], axis=0)
    errs = np.array(
        [
            np.linalg.norm((dv - u)[use], axis=1) * dt[use]
            for u in [old, v, FREE * x, GAS * x, coast_drift]
        ]
    )
    order = np.argsort(errs[0])
    for err, name, color, marker in zip(
        errs,
        ["2017 table", "New tracks", "Coasting", "Gas rate", "Coast + drift"],
        [GREY, GREEN, RUST, INK, "#7543A5"],
        ["o", "o", "+", "x", "2"],
        strict=True,
    ):
        ax.scatter(
            np.arange(1, 1 + use.sum()),
            err[order],
            c=color,
            s=23 if marker == "o" else 42 if marker == "2" else 27,
            marker=marker,
            lw=1,
            alpha=0.90,
            label=f"{name}  {np.sqrt(np.mean(err**2)):.1f}",
        )
    ax.set_xlabel("34 knots ordered by increasing error in the 2017 table")
    ax.set_ylabel("1990s to 2003 displacement error (mas)")
    ax.grid(axis="y", color=PALE)
    ax.set_ylim(-9, max(290, errs.max() + 15))
    ax.set_xlim(0, 35)
    ax.legend(
        title="Vector RMS (mas)",
        title_fontsize=9,
        frameon=False,
        ncol=2,
        fontsize=9,
        loc="upper left",
        columnspacing=0.85,
        handlelength=1,
    )
    ax = fig.add_axes([0.649, 0.114, 0.31, 0.285])
    style(ax, "D   Apparent year of origin")
    keys = ["ag", "mg", "wg", "wm", "eg", "mr"]
    labels = [
        "2003–24 · primary",
        "2014–24",
        "2000–24",
        "2000–14",
        "1994–96 to 2024",
        "2014–24 red",
    ]
    ax.axvline(1054.5, color=RUST, lw=1.5, ls="--")
    ax.axvline(1105.5, color=INK, lw=1.6)
    ax.set_ylim(-0.65, 6.12)
    ax.set_xlim(1030, 1162)
    ax.set_yticks(
        range(5, -1, -1),
        [f"{l}  ({int(st.loc[k, 'n'])})" for l, k in zip(labels, keys, strict=True)],
        fontsize=9.5,
    )
    ax.tick_params(axis="y", length=0, pad=6)
    for j, k in enumerate(keys):
        row = st.loc[k]
        c = BLUE if k == "ag" else RUST if k == "mr" else GREEN
        s = row["budget"] if k != "mr" else row["jackknife"]
        low, high = 2014.75 - 1000 / (row.slope + s * np.array([-1.0, 1.0]))
        ax.errorbar(
            row.year,
            5 - j,
            xerr=[[row.year - low], [high - row.year]],
            fmt="o",
            ms=7,
            mfc=c if k != "mr" else "white",
            color=c,
            capsize=4,
            lw=2,
        )
    for t, y, col in [(1054.5, "1054", RUST), (1105.5, "Gas · 1105.5", INK)]:
        ax.text(
            t,
            5.77,
            y,
            color=col,
            ha="center",
            va="center",
            fontsize=9.5,
            weight="bold",
            bbox={"color": "white", "pad": 1.4},
        )
    ax.set_xlabel("Calendar year if today’s speed held throughout")
    fig.text(
        0.082,
        0.042,
        "C   Coasting with a common drift fits the early displacements best.",
        fontsize=9,
        color=GREY,
    )
    fig.text(
        0.562,
        0.042,
        "D   Field + method errors. Open red point shows field scatter only.",
        fontsize=9,
        color=GREY,
    )
    fig.savefig("dust.png", dpi=170, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    main()
