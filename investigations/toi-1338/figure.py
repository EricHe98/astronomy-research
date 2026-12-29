"""Publication figure, regenerated without network or cache."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from ground import compare, kernel, point, system
from score import PUB_DURATION, PUB_ERR, PUBLISHED, load, ph_errors
from transits import ALL_CENTERS, ALL_SECTORS, fit, shape, uneclipsed

INK = "#162c43"
BLUE = "#006d73"
RED = "#b54824"
GRAY = "#596b7c"
PALE = "#e6ecef"
NAMES = ["March", "June", "September", "December"]
plt.rcParams.update(
    {
        "font.size": 10.5,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "axes.edgecolor": "#adbac5",
        "font.family": "DejaVu Sans",
    }
)


def binned(t, y, e, width, extra=0):
    xx = []
    yy = []
    ee = []
    ii = np.floor(t / width)
    for j in np.unique(ii):
        k = ii == j
        if k.sum() < 3:
            continue
        xx.append(t[k].mean())
        yy.append(y[k].mean())
        ee.append(
            np.hypot(
                extra, max(np.std(y[k], ddof=1), np.sqrt(np.mean(e[k] ** 2))) / np.sqrt(k.sum())
            )
        )
    return np.array(xx), np.array(yy), np.array(ee)


def transits(ax, series, i, center, h):
    a = fit(series, i)
    t, f, e = series[:3]
    x = t - ALL_CENTERS[i]
    k = (abs(x) < 0.79) & uneclipsed(t)
    med = np.median(f[k])
    y = (f / med - 1) * 1000 - np.polynomial.polynomial.polyval(x, a["fit"][3:])
    u = (t - center) * 24
    k &= abs(u) < 7.24
    xx, yy, ee = binned(u[k], y[k], 1000 * e[k] / med, 0.3333333)
    ax.errorbar(
        xx, yy, ee, fmt="o", ms=3.7, color=INK, ecolor="#8498a5", elinewidth=0.9, zorder=2
    )
    tt = np.linspace(-7.25, 7.25, 601)
    for mid, d, col, ls in [(center, h, RED, "--"), (a["mid"], a["h"], BLUE, "-")]:
        ax.plot(
            tt, -a["depth"] * shape(tt / 24 + center - mid, d, i, 120), color=col, lw=2, ls=ls
        )
    ax.axvline(0, color="#b3bec3", lw=0.8, ls=":", zorder=0)
    ax.set(xlim=(-7.25, 7.25), xticks=np.arange(-6, 7, 2), ylim=(-5.7, 2.9), yticks=[-4, -2, 0])
    ax.grid(axis="y", color=PALE)
    ax.text(
        0.015,
        0.065,
        NAMES[i - 10] + "   ·   S" + str(ALL_SECTORS[i]),
        fontsize=10,
        weight="bold",
        transform=ax.transAxes,
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.8, "alpha": 0.86},
    )
    if i != 13:
        ax.set_xticklabels([])
    else:
        ax.set_xlabel("Hours from the published midpoint")


def ground(ax, test):
    visits = test["ground"]["visits"]
    systems = [system(visits[j], "supplied") for j in (3, 4)]
    for j, (t, P, y, X, W) in enumerate(systems):
        u = (t - 4025.5927) * 24
        err = np.array(visits[3 + j])[:, 2] * 1000
        xx, yy, ee = binned(u, y, err, 0.166667, 0.5)
        a = ax[j]
        a.errorbar(xx, yy, ee, fmt="o", color=INK, ecolor="#98a8b6", ms=4, lw=1)
        measured = test["98"]["fits"]["sap"]
        for c, h, col, ls in [(4025.5927, 6.31, RED, "--"),
                              (measured["mid"], measured["h"], BLUE, "-")]:
            depth = point(systems, c, h, 13)[1]
            loss = depth * kernel(t, c, h, 13)
            model = X @ np.linalg.lstsq(W @ X, W @ (y + loss), rcond=None)[0] - loss
            a.plot(u, model, ls=ls, color=col, lw=2)
        a.set(ylim=(-4.6, 4.6), yticks=[-4, -2, 0, 2, 4])
        a.set_title(
            ["South Africa  ·  entry", "Chile  ·  exit"][j], loc="left", size=10.5, weight="bold"
        )
        a.grid(axis="y", color=PALE)
        if j == 0:
            a.set_ylabel("Relative light (ppt)")
        else:
            a.set_yticklabels([])


def main():
    test = load("test.json.gz")
    fig = plt.figure(figsize=(14, 9.2), facecolor="white")
    fig.text(
        0.058,
        0.944,
        "TOI-1338 b   /   Four late transits across a moving star",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.059,
        0.903,
        "The planet crosses one star of a binary. In 2025 its shadow arrived 34–58 minutes after the published predictions.",
        fontsize=12,
        color=GRAY,
    )
    fig.text(0.059, 0.83, "A   TESS measured every crossing", weight="bold", fontsize=13)
    fig.text(0.553, 0.83, "B   Timing offsets from the 2024 forecast", weight="bold", fontsize=13)
    fig.text(
        0.553, 0.432, "C   Two telescopes caught the December edges", weight="bold", fontsize=13
    )
    handles = [
        Line2D([], [], color=BLUE, lw=2, label="TESS timing"),
        Line2D([], [], color=RED, ls="--", lw=2, label="Wang & Liu timing"),
    ]
    fig.legend(
        handles=handles,
        ncol=2,
        loc="upper left",
        bbox_to_anchor=(0.053, 0.821),
        frameon=False,
        fontsize=10,
    )
    fig.text(
        0.545,
        0.395,
        f"LCO · 10 min bins · supplied regressors, Δχ² = {compare(test, [3, 4], 2, 'supplied')[0]:.2f}",
        color=GRAY,
        fontsize=10,
    )
    gs = fig.add_gridspec(4, 1, left=0.079, right=0.493, top=0.771, bottom=0.137, hspace=0.11)
    fig.text(
        0.025, 0.455, "Relative light (parts per thousand)", rotation=90, va="center", fontsize=11
    )
    a = fig.add_axes([0.60, 0.553, 0.355, 0.22])
    stamps = np.load("windows.npz")
    ref = np.r_[PUBLISHED, 4025.5927]
    err = np.r_[PUB_ERR, 0.0159 * 1440]
    for k, s in enumerate(ALL_SECTORS[-4:]):
        fitset = test[str(s)]["fits"]
        mid = fitset["sap"]["mid"]
        sigma = np.hypot(ph_errors(fitset, 10 + k)[0], 4)
        transits(
            fig.add_subplot(gs[k]),
            stamps[f"{s}_sap"],
            10 + k,
            ref[k],
            np.r_[PUB_DURATION, 6.31][k],
        )
        delta = (mid - ref[k]) * 1440
        a.bar(k, 2 * err[k], bottom=-err[k], width=0.60, color="#f5dfd4", edgecolor="none")
        a.errorbar(k, delta, yerr=sigma, fmt="o", color=BLUE, capsize=4, ms=7, lw=2)
        a.text(
            k,
            delta + sigma + 4,
            f"+{delta:.0f}",
            color=BLUE,
            ha="center",
            weight="bold",
            fontsize=11,
        )
        stars = [r[3] for r in test["audit"]["stellar"] if r[1] == "A" and r[0] == s]
        a.plot(
            k + np.linspace(-0.06, 0.06, len(stars)) if len(stars) > 1 else [k],
            stars,
            marker="x",
            ls="none",
            ms=6,
            color=INK,
        )
    a.axhline(0, color=RED, ls="--", lw=1)
    a.set(
        xticks=range(4),
        xticklabels=["Mar", "Jun", "Sep", "Dec¹"],
        ylabel="Minutes late",
        ylim=(-35, 101),
        yticks=[-30, 0, 30, 60, 90],
    )
    a.grid(axis="y", color=PALE, zorder=-2)
    a.legend(
        handles=[
            Line2D([], [], marker="o", color=BLUE, lw=0, label="TESS ±1σ"),
            Patch(color="#f5dfd4", label="Forecast ±1σ"),
            Line2D([], [], marker="x", color=INK, lw=0, label="Stellar eclipses"),
        ],
        loc="lower left",
        bbox_to_anchor=(-0.14, 1.0),
        ncol=3,
        columnspacing=1,
        frameon=False,
        fontsize=9.5,
    )
    fig.text(
        0.553,
        0.493,
        "¹ December was tested separately. September is sensitive to stray light.",
        fontsize=9.4,
        color=GRAY,
    )
    ground(
        [fig.add_axes([0.593, 0.137, 0.16, 0.202]), fig.add_axes([0.793, 0.137, 0.16, 0.202])],
        test,
    )
    fig.text(
        0.77, 0.087, "Hours from the published December midpoint", ha="center", fontsize=10.5
    )
    fig.text(
        0.059,
        0.034,
        "TESS points are 20 min averages. Bars on flux points describe bin noise. Timing errors include extraction and seasonal terms. All four predictions share an orbit model.",
        color=GRAY,
        fontsize=9.2,
    )
    fig.savefig("transits.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
