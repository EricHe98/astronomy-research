"""Redraw the Kepler-9 evidence from the archived fluxes and sky trajectories."""

import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from verify import data, stress, widths, FULL, index
from ground import forecast, night, GKEYS
from model import K

ink = "#142C44"
muted = "#52697F"
gray = "#DDE5EB"
blue = "#006F80"
orange = "#C44418"
colors = [orange, blue]


def title(ax, key, header):
    ax.text(
        0,
        1.11,
        key + "   " + header,
        color=ink,
        fontsize=14,
        fontweight=700,
        transform=ax.transAxes,
    )


def style(ax):
    ax.spines[["right", "top", "left", "bottom"]].set_visible(False)
    ax.tick_params(length=0, pad=5, labelcolor=muted)
    ax.grid(axis="y", color=gray, linewidth=0.8)
    ax.set_axisbelow(True)


def geometry(ax, v, s):
    ax.set_xlim(-1.37, 4.07)
    ax.set_ylim(-1.44, 1.29)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    title(ax, "A", "Two ways to cross the star")
    for b, x, label in ((1, 0, "Same side"), (0, 2.7, "Opposite sides")):
        ax.add_patch(
            Circle((x, 0), 1, facecolor="#FFE0A0", edgecolor="#EBBB6B", lw=1.2)
        )
        for r in np.linspace(0.99, 0.05, 65):
            ax.add_patch(
                Circle((x, 0), r, facecolor="#FFF8D9", alpha=0.035, edgecolor="none")
            )
        ax.plot([x - 1.15, x + 1.15], [0, 0], color="#956C2E", lw=0.85, ls=":")
        ax.scatter([x], [0], s=9, color="#956C2E")
        for j in [0, 1]:
            n = [0, 375][j]
            a = s[0, b, n, 2] / v[0, b, 1] * np.sign(v[0, b, 7 + 6 * j] - 90)
            half = np.sqrt(1 - a * a)
            ax.plot(
                [x - half, x + half],
                [a, a],
                color=colors[b],
                lw=1.8,
                ls="-" if b else "--",
            )
            ax.add_patch(
                Circle((x + [-0.28, 0.2][j], a), K[j], facecolor=ink, zorder=5)
            )
            ax.text(
                x - half - 0.07,
                a,
                "bc"[j],
                va="center",
                ha="right",
                weight=700,
                color=ink,
            )
        ax.text(x, -1.26, label, ha="center", color=colors[b], weight=700, fontsize=12)
    ax.text(
        0,
        -0.17,
        "Kepler in 2009  ·  small track tilts omitted  ·  dotted line through center",
        color=muted,
        fontsize=9.4,
        transform=ax.transAxes,
    )


def kepler(ax, obs, v, s):
    style(ax)
    title(ax, "B", "Kepler measured opposite trends")
    d = widths(s, v)
    for j in [0, 1]:
        part = obs[obs[:, 0] == j]
        for q in np.unique(part[:, 2]):
            x = part[part[:, 2] == q]
            sem = np.linalg.norm(np.hypot(4, 60 * x[:, 6])) / len(x)
            if len(x) > 1:
                sem = max(sem, 60 * x[:, 4].std(ddof=1) / np.sqrt(len(x)))
            ax.errorbar(
                2000 + (x[:, 3].mean() - 1545) / 365.25,
                60 * x[:, 4].mean(),
                sem,
                fmt=["o", "s"][j],
                ms=4.4,
                color=ink,
                ecolor="#8297A9",
                capsize=2,
                lw=1,
            )
        for b in [0, 1]:
            x = s[0, b, :, 1]
            m = (s[0, b, :, 0] == j) & (x < 6455)
            ax.plot(
                2000 + (x[m] - 1545) / 365.25,
                d[0, b, m] * 60,
                color=colors[b],
                ls="-" if b else "--",
                lw=2.1,
            )
    ax.set(
        ylabel="Crossing duration  (minutes)",
        xlim=(2009.15, 2013.7),
        xticks=[2010, 2011, 2012, 2013],
        ylim=(242, 293),
    )
    ax.text(2013.48, 272, "c", color=ink, weight=700)
    ax.text(2013.48, 254, "b", color=ink, weight=700)
    ax.text(
        0,
        -0.17,
        "Quarter means with error bars  ·  circles for b, squares for c",
        transform=ax.transAxes,
        color=muted,
        fontsize=9.5,
    )


def ground_panel(ax, raw, v, s):
    style(ax)
    title(ax, "C", "Ground data favor the same side")
    p = [forecast(q, raw, r[1]) for q, r in zip(s[0], v[0])]
    z = night(raw, p)
    a = stress(raw, v, s)[:, :, 1]
    ax.grid(False)
    ax.set(
        xlim=(-26, 29),
        ylim=(-0.74, 2.58),
        yticks=[2, 1, 0],
        yticklabels=["Jul 2015   b", "May 2017   c", "Jun 2017   b"],
        xticks=[-20, -10, 0, 10, 20],
        xlabel="Improvement in fit for same side  (Δχ²)",
    )
    ax.axvline(0, color=ink, lw=1)
    for i, y in enumerate([2, 1, 0]):
        vals = a[:, i]
        ax.plot(
            [vals.min(), vals.max()],
            [y, y],
            color="#B4C3CF",
            lw=3,
            solid_capstyle="round",
        )
        ax.scatter(vals, np.full(len(vals), y), color=muted, s=10, alpha=0.65, zorder=4)
        ax.scatter(z[i, 1], y, color=blue, edgecolor="white", s=96, zorder=5, lw=1.3)
        ax.text(
            z[i, 1], y + 0.24, f"+{z[i,1]:.1f}", color=blue, ha="center", weight=700
        )
    ax.text(
        -24, -0.55, "Opposite sides", color=orange, ha="left", fontsize=10, weight=700
    )
    ax.text(26, -0.55, "Same side", color=blue, ha="right", fontsize=10, weight=700)
    ax.text(
        0,
        -0.29,
        "Fitted times  ·  large dots show primary fits, small dots show 36 variants",
        transform=ax.transAxes,
        color=muted,
        fontsize=9.5,
    )


def future(ax, v, s):
    style(ax)
    title(ax, "D", "A 2027 test with planet c")
    draws = np.load("orbits.npz")["draws"]
    x = np.arange(8)
    d = widths(s, v)[:, :, 542:550] * 60
    for b in (0, 1):
        c = colors[b]
        y = d[0, b]
        lower, upper = np.percentile(draws[b, :, :, 1] * 60, [16, 84], axis=0)
        ax.fill_between(x, lower, upper, color=c, alpha=0.14, lw=0)
        ax.plot(
            x, y, color=c, lw=2, ls="-" if b else "--", marker="o" if b else "D", ms=4.5
        )
        for f in (np.min, np.max):
            ax.plot(x, f(d[FULL, b], axis=0), color=c, lw=1.1, ls=":")
    ax.set(
        ylabel="Predicted duration  (minutes)",
        xticks=x,
        xticklabels=[
            "Mar\n11",
            "Apr\n19",
            "May\n28",
            "Jul\n5",
            "Aug\n13",
            "Sep\n21",
            "Oct\n30",
            "Dec\n8",
        ],
        ylim=(161, 294),
        xlim=(-0.25, 7.3),
    )
    ax.text(3.5, 278, "Opposite sides", color=orange, ha="center", weight=700)
    ax.text(0.8, 170, "Same side", color=blue, ha="center", weight=700)
    ax.text(
        0,
        -0.29,
        "Barycentric dates  ·  shading spans local 16–84%, dotted lines bound refits",
        transform=ax.transAxes,
        color=muted,
        fontsize=9.5,
    )


def main():
    obs, raw, v, s = data()
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.labelcolor": ink,
            "axes.labelpad": 8,
            "font.family": "DejaVu Sans",
            "savefig.dpi": 170,
        }
    )
    fig, ax = plt.subplots(2, 2, figsize=(14.2, 9.6))
    fig.subplots_adjust(
        top=0.80, left=0.09, bottom=0.125, right=0.97, hspace=0.66, wspace=0.28
    )
    fig.text(
        0.055,
        0.935,
        "Kepler-9  |  Which paths do the two planets take?",
        fontsize=24,
        weight=700,
        color=ink,
    )
    fig.text(
        0.056,
        0.885,
        "Both models fit the transit times. The length of each crossing favors two paths on the same side of center.",
        color=muted,
        fontsize=14,
    )
    geometry(ax[0, 0], v, s)
    kepler(ax[0, 1], obs, v, s)
    ground_panel(ax[1, 0], raw, v, s)
    future(ax[1, 1], v, s)
    fig.savefig("crossings.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
