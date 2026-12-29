"""Evidence figure from the checked-in measurements and measured bandpasses."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle

from measure import T0, P
from physical import color, competing, predict
from tests import BASE

INK = "#192f42"
K = "#166d98"
T = "#b44416"
GREY = "#697f8e"
GREEN = "#247c68"
plt.rcParams.update(
    {
        "font.size": 10.4,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "text.color": INK,
        "axes.edgecolor": "#adc0c7",
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.titlecolor": INK,
        "axes.titleweight": "bold",
    }
)


def orbit(ax):
    ax.set_aspect("equal")
    ax.set_xlim(-0.43, 0.43)
    ax.set_ylim(-0.194, 0.194)
    ax.axis("off")
    ax.set_title("A    A close encounter every 41.8 days", loc="left", pad=12)
    u = np.linspace(0, 2 * np.pi, 401)
    for a, c, radius in [
        (-0.3956 * 2.39 / 4.72, K, 2.20),
        (0.3956 * 2.33 / 4.72, T, 2.33),
    ]:
        ax.plot(
            a * (np.cos(u) - 0.8335),
            a * np.sin(u) * np.sqrt(1 - 0.8335**2),
            color=c,
            lw=1.5,
        )
        ax.add_patch(
            Circle((a * (1 - 0.8335), 0), radius * 0.00465047, color=c, zorder=3)
        )
    ax.scatter(0, 0, marker="+", s=28, color=GREY)
    ax.annotate(
        "0.066 au apart",
        (0.012, 0.014),
        xytext=(0.02, 0.155),
        ha="center",
        fontsize=10,
        arrowprops={"arrowstyle": "-", "color": GREY},
    )
    ax.text(-0.2, -0.002, "Two stars", ha="center", va="center", weight="bold")
    ax.text(0.2, -0.002, "2.3–2.4 Suns each", ha="center", va="center", weight="bold")
    ax.text(
        0,
        -0.173,
        "Orbital plane, to scale  ·  Welsh et al. (2011)",
        ha="center",
        fontsize=9,
        color=GREY,
    )


def envelope(ax, d):
    ax.set_title("B    When the two waves oppose each other", loc="left", pad=12)
    x = np.linspace(-0.5, 0.5, 600)

    def shape(r, p):
        return 100 * abs(1 + r * np.exp(2j * np.pi * (x + p))) / (1 + r)

    for rows, c, label in [(d[:8], K, "Kepler 2009–13"), (d[-3:], T, "TESS 2022–24")]:
        curves = np.stack(
            [
                shape(k.ratio + v * k.e_ratio, k.beat + w * k.e_phase)
                for k in rows
                for v in [-1, 0, 1]
                for w in [-1, 0, 1]
            ]
        )
        ax.fill_between(x * P, curves.min(0), curves.max(0), color=c, alpha=0.15, lw=0)
        ax.plot(
            x * P,
            np.median([shape(k.ratio, k.beat) for k in rows], axis=0),
            c=c,
            lw=2.4,
            label=label,
        )
    ax.set(
        xlim=(-21, 21),
        ylim=(0, 106),
        xlabel="Days from closest approach",
        ylabel="Beat amplitude  /  maximum (%)",
    )
    ax.set_xticks([-20, -10, 0, 10, 20])
    ax.axvline(0, color=GREY, ls=":", lw=1.1)
    ax.legend(loc="lower left", frameon=False, fontsize=9)
    ax.text(20, 4, "Two-mode fits", fontsize=8.5, ha="right", color=GREY)


def points(ax, x, y, err):
    ax.axvspan(2013.39, 2019.55, color="#f1f5f6", zorder=-4)
    ax.text(
        2016.4,
        0.93,
        "Gap between missions",
        fontsize=8.8,
        color=GREY,
        ha="center",
        transform=ax.get_xaxis_transform(),
    )
    ax.set_xlim(2008.8, 2025.6)
    ax.set_xticks([2010, 2013, 2016, 2019, 2022, 2025])
    for idx, c, s, label in [
        (slice(0, 8), K, "o", "Kepler"),
        (slice(8, 13), T, "s", "TESS"),
    ]:
        ax.errorbar(
            x[idx],
            y[idx],
            yerr=err[idx],
            color=c,
            fmt=s,
            ms=5,
            lw=1.4,
            capsize=2.4,
            label=label,
            zorder=4,
        )
    ax.set_xlabel("Year")
    ax.grid(axis="y", color="#e6ecef", zorder=-1)
    ax.set_axisbelow(True)


def ratio(ax, x, d, rival):
    ax.set_title("C    The two amplitudes are less evenly matched", loc="left", pad=12)
    points(ax, x, d.ratio, d.e_ratio)
    with np.load("curves.npz") as z:
        limit = min(color(z, en)[1] for en in (True, False))
    ax.hlines(0.77211, 2009, 2025.5, colors=GREY, ls="--", label="Kepler ratio")
    ax.hlines(
        0.77211 * limit,
        2019.3,
        2025.5,
        colors=GREEN,
        ls=":",
        lw=2.1,
        label="Pure area/temperature limit",
    )
    ax.scatter(
        x[10:],
        rival[10:],
        marker="D",
        s=33,
        edgecolors="#734998",
        facecolors="none",
        lw=1.35,
        label="Close tone",
        zorder=6,
    )
    ax.set(ylabel="Amplitude ratio  ·  91 / 90", ylim=(0.19, 0.91))
    ax.legend(frameon=False, loc="lower left", fontsize=9, ncol=2)


def advance(ax, x, d, rival):
    ax.set_title("D    The beat also peaks earlier in the orbit", loc="left", pad=12)
    points(ax, x, (d.beat - BASE) * P, d.e_phase * P)
    ax.axhline(0, color=GREY, ls="--", lw=1.3)
    ax.text(2014.1, 0.48, "Unchanged", color=GREY, fontsize=9)
    ax.scatter(
        x[8:],
        (d.literal[8:] - BASE) * P,
        marker="+",
        s=72,
        lw=1.8,
        c=GREEN,
        zorder=5,
        label="Published spacing",
    )
    ax.scatter(
        x[8:],
        (d.trend[8:] - BASE) * P,
        marker="v",
        s=42,
        facecolors="white",
        edgecolors=INK,
        zorder=4,
        label="Kepler trend",
    )
    ax.scatter(
        x[10:],
        (rival[10:] - BASE) * P,
        marker="D",
        s=33,
        edgecolors="#734998",
        facecolors="none",
        lw=1.35,
        label="Close tone",
        zorder=6,
    )
    ax.set(ylabel="Days earlier than Kepler average", ylim=(-2.1, 11.2))
    h, l = ax.get_legend_handles_labels()
    ax.legend(
        [h[l.index(k)] for k in ("Published spacing", "Kepler trend", "Close tone")],
        ["Published spacing", "Kepler trend", "Close tone"],
        loc="center left",
        frameon=False,
        fontsize=9,
    )


if __name__ == "__main__":
    d = np.genfromtxt(
        "seasons.csv", delimiter=",", names=True, dtype=None, encoding="utf8"
    ).view(np.recarray)
    x = 2000 + (d.t + T0 - 2451545) / 365.25
    fig = plt.figure(figsize=(13.4, 8.8))
    fig.text(
        0.062,
        0.945,
        "KOI-54    /    The stars’ two strongest oscillations cancel less completely",
        fontsize=17.5,
        weight="bold",
    )
    fig.text(
        0.063,
        0.902,
        "The two-wave fits retain 12–13% of peak amplitude in Kepler and 37–38% in later TESS light at the quietest phase.",
        fontsize=11.2,
    )
    orbit(fig.add_axes([0.065, 0.538, 0.4, 0.26]))
    envelope(fig.add_axes([0.562, 0.54, 0.401, 0.26]), d)
    model = competing(
        d.t[:8],
        d.beat[:8],
        d.ratio[:8],
        d.e_phase[:8],
        d.e_ratio[:8],
        vary_response=False,
    )[0]
    a, ph = predict(model, d.t, np.arange(len(d)) >= 8)
    ratio(fig.add_axes([0.065, 0.14, 0.4, 0.246]), x, d, a)
    advance(fig.add_axes([0.562, 0.14, 0.401, 0.246]), x, d, ph)
    fig.text(
        0.065,
        0.046,
        "Bars show working uncertainties. Shading in B spans the window fits and their uncertainties. Diamonds test a close tone fitted to Kepler alone.",
        color=GREY,
        fontsize=9.4,
    )
    fig.text(
        0.065,
        0.021,
        "The telescopes measure different colors. The simple color comparison excludes mixtures of temperature and area changes within a single wave.",
        color=GREY,
        fontsize=9.4,
    )
    fig.savefig("beat.png", dpi=180)
