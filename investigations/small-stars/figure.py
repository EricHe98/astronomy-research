"""Redraw the orbit, blind check, eclipse colours and timing."""

from pathlib import Path
import os
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from orbit import projected, strength, row_scores
from extract import small
from lines import profiles, TARGET
from obtain import stars
from photometry import summarize
from timing import timing, P

INK = "#172e44"
BLUE = "#126898"
RED = "#bd4924"
GREY = "#627386"
GREEN = "#147a69"


def panel(ax, letter, title, sub):
    ax.set_title(
        letter + "    " + title,
        loc="left",
        fontsize=14,
        weight="bold",
        color=INK,
        pad=28,
    )
    ax.text(0, 1.038, sub, transform=ax.transAxes, color=GREY, fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#dce4ea", lw=0.8)
    ax.set_axisbelow(True)


def orbit(ax):
    d = pd.read_csv("velocities.csv")
    s = stars().loc[TARGET]
    x = np.linspace(0, 1, 501)
    u = projected(2454833 + s.epoch + P * x, s)
    phase = ((d.bjd_tdb - 2454833 - s.epoch) / P) % 1
    colors = [BLUE, RED, GREY]
    labels = ["A   bright", "B   faint", "C   nearly still"]
    for j, col in enumerate("ABC"):
        a, b = np.linalg.lstsq(
            np.c_[d.phase_factor, np.ones(len(d))], d["model_" + col], rcond=None
        )[0]
        v = a * u + b
        ax.plot(x, v, c=colors[j], lw=1.7, ls="--" if j == 2 else "-", label=labels[j])
        spread = np.sqrt(np.mean((d["local_" + col] - d["model_" + col]) ** 2))
        for keep, m in [(d.plate == 7441, "D"), (d.plate != 7441, "o")]:
            ax.errorbar(
                phase[keep],
                d.loc[keep, "local_" + col],
                np.maximum(d.loc[keep, "formal_" + col], spread),
                c=colors[j],
                fmt=m,
                ms=4.7,
                mec="white",
                mew=0.65,
                elinewidth=1,
                alpha=0.93,
            )
    ax.legend(ncol=3, loc="upper center", columnspacing=1.4)
    ax.set(
        xlim=(-0.02, 1.02),
        ylim=(-146, 146),
        xlabel="Fraction of the 5.777-day orbit from primary eclipse",
        ylabel="Line-of-sight velocity  (km/s)",
    )


def scores(ax):
    d = np.load("fit.npz")
    m, b = small()
    u = projected(m[:, 0], stars().loc[TARGET])
    p = profiles(b, u, d["tr"], mask=False, replay=True)[:2].sum(1)
    x = np.arange(-180.0, 181.0)
    ax.axvline(113, color=INK, ls=":", lw=1.2)
    for sel, c, title in [
        (slice(None, 17), BLUE, "17 discovery visits"),
        (slice(17, None), RED, "8 withheld visits"),
    ]:
        h = strength(row_scores(p[:, sel], d["tr"][0], u[sel], x).sum(-1))
        ax.plot(x, h, c=c, lw=2, label=title)
        ax.scatter(113, h[293], color=c, zorder=5, s=35, ec="white")
        ax.axhline(strength(p[:, sel].sum(1)).max(), color=c, ls="--", lw=1)
    ax.legend(loc="upper left")
    ax.annotate(
        "113 predicted",
        (113, 39.4),
        xytext=(92, 37),
        ha="right",
        color=INK,
        arrowprops=dict(arrowstyle="-", color=INK),
    )
    ax.set(
        xlim=(-180, 180),
        xlabel="Trial speed of B  (km/s)     •     negative follows A",
        ylabel="Matched spectrum score",
        xticks=np.arange(-180, 181, 60),
    )


def colors(ax, d):
    z = summarize(d["near"])
    z = z[(z[:, 1] >= 2) & (z[:, 4] >= 2)]
    ax.axhspan(0.12, 0.17, facecolor="#ebf6f1", zorder=-10)
    ax.axhline(0.14, color=GREEN, ls=":", lw=1.6)
    ax.text(-0.33, 0.163, "Cool star prediction", color=GREEN, fontsize=10)
    for j, (sel, c) in enumerate(
        [
            (z[:, 0] < 0, BLUE),
            ((z[:, 0] > 0) & (z[:, 0] < 100), RED),
            (z[:, 0] > 100, GREY),
        ]
    ):
        v = z[sel, 5] / z[sel, 2]
        x = np.linspace(-0.23, 0.23, len(v)) + j
        ax.scatter(x, v, c=c, s=28, alpha=0.7, edgecolors="white", lw=0.5)
        ax.errorbar(
            j,
            np.median(v),
            np.std(v, ddof=1),
            fmt="s",
            c=INK,
            capsize=5,
            ms=6,
            zorder=7,
        )
        if not j:
            ax.axhline(np.median(v), c=BLUE, ls="--", lw=1.3)
    ax.set(
        xlim=(-0.42, 2.42),
        ylim=(0.069, 0.176),
        ylabel="Secondary / primary depth",
        xticks=[0, 1, 2],
        xticklabels=[
            "Kepler\n17 quarters",
            "TESS · QLP\n10 sectors",
            "TESS · 2 min\n6 of the same sectors",
        ],
    )


def clocks(ax, d):
    s, t, a, b, c, e = timing(d).T
    use = (s < 0) | (s > 70)
    X = np.c_[np.ones(len(s)), t - 2, (t - 2) ** 2]
    fits = np.linalg.lstsq(X[use], a[use], rcond=None)[0]
    x = np.linspace(0, max(t), 250)
    ax.plot(
        x + 2009,
        np.polyval(fits[::-1], x - 2),
        color=INK,
        lw=1.4,
        label="Joint quadratic",
        zorder=2,
    )
    ax.axhline(0, ls="--", lw=1, c=GREY, label="Published linear clock")
    for y, z, col, m, label in [
        (a, c, BLUE, "o", "Primary"),
        (b, e, RED, "^", "Secondary"),
    ]:
        # No timing fit to the long-cadence QLP reductions where SPOC overlaps.
        ax.errorbar(
            t[use] + 2009,
            y[use],
            np.maximum(abs(y - z)[use], np.where(s < 0, 0.10, 1.0)[use]),
            fmt=m,
            color=col,
            ms=5,
            capsize=2,
            mec="white",
            mew=0.6,
            lw=1,
            label=label,
        )
        ax.scatter(
            t[~use] + 2009, y[~use], facecolors="none", edgecolors=col, marker=m, s=38
        )
    ax.legend(loc="upper left", ncol=1)
    ax.set(
        xlabel="Year",
        ylabel="Arrival minus prediction  (min)",
        ylim=(-4, 41),
        xticks=np.arange(2009, 2025, 3),
    )


def main():
    os.chdir(Path(__file__).resolve().parent)
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.edgecolor": "#728391",
            "xtick.color": GREY,
            "ytick.color": GREY,
            "axes.labelpad": 7,
            "legend.fontsize": 9.5,
            "legend.frameon": False,
        }
    )
    d = np.load("events.npz")
    fig, ((a, b), (c, e)) = plt.subplots(2, 2, figsize=(14, 10))
    fig.subplots_adjust(
        top=0.82, bottom=0.112, hspace=0.54, wspace=0.245, left=0.072, right=0.976
    )
    fig.text(
        0.072,
        0.943,
        "The faint star moves more than twice as fast",
        fontsize=24,
        weight="bold",
    )
    fig.text(
        0.073,
        0.902,
        "KIC 6449358    /    The velocity ratio weighs the eclipsing pair. A third spectrum stays close to one velocity.",
        fontsize=13,
        color=GREY,
    )
    panel(
        a,
        "A",
        "Three spectra, one eclipsing pair",
        "Local fits initialized on the joint orbit. Diamonds mark plate 7441.",
    )
    orbit(a)
    panel(
        b,
        "B",
        "Does the prediction repeat?",
        "No velocity masks. Dashes show the best stationary score.",
    )
    scores(b)
    panel(
        c,
        "C",
        "More red light disappears",
        "Dots show individual quarters or sectors. Bars give their scatter.",
    )
    colors(c, d)
    panel(
        e,
        "D",
        "Both eclipses arrive late",
        "Open symbols show overlapping longer exposures. Cause unresolved.",
    )
    clocks(e, d)
    fig.text(
        0.072,
        0.022,
        "APOGEE DR17    /    Kepler    /    TESS QLP and SPOC      •      Joint fits and timing checks are retrospective. See the report for systematic errors.",
        fontsize=10,
        color=GREY,
    )
    fig.savefig("orbit.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    main()
