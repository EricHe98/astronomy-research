"""Recompute each plotted point from the compact series."""

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle
import numpy as np
from velocity import Pieces, cycles, GBM
from stress import level
from forecast import clocks
from blocks import dates, phasing
from flares import Days, yearly
from alternatives import spin_steps, spin_clock, stream
from verify import data, HERE

INK = "#132f45"
DARK = "#0e4055"
BLUE = "#126cab"
TEAL = "#007970"
RED = "#bf4929"
GREY = "#5b6e7b"
GOLD = "#f0bc49"
year = lambda t: 2000 + (t - 51544.5) / 365.25


def panel(ax, label, title):
    ax.set_title(
        label + "   " + title, loc="left", pad=12, color=INK, fontsize=13, weight="bold"
    )
    ax.grid(axis="y", color="#dbe4e9", lw=0.7, zorder=-3)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#b6c4ca")
    ax.tick_params(length=3)


def orbit(ax, lag):
    panel(ax, "A", "A pulse every eleven minutes")
    ax.set_aspect("equal")
    ax.axis("off")
    e = 0.462

    def xy(E):
        return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)

    a = np.linspace(0, 2 * np.pi, 401)
    ax.plot(*xy(a), color=GREY, lw=1.7)
    for day in np.arange(2, 40, 3):
        E = day / 41.48 * 2 * np.pi
        for _ in range(12):
            E = day / 41.48 * 2 * np.pi + e * np.sin(E)
        ax.scatter(*xy(E), s=16, c=GREY)
    ax.add_patch(Circle((0, 0), 0.33, facecolor="#ffe4a3", edgecolor="#cf9225"))
    ax.text(0, 0.0, "Wray\n977", ha="center", va="center", weight="bold", fontsize=10)
    E = lag / 41.48 * 2 * np.pi
    for _ in range(12):
        E = lag / 41.48 * 2 * np.pi + e * np.sin(E)
    ax.annotate(
        "Flare peak",
        xy=xy(E),
        xytext=(0.66, -0.62),
        color=RED,
        arrowprops=dict(arrowstyle="-", color=RED),
        ha="center",
    )
    ax.scatter(*xy(E), marker="*", s=190, color=RED, zorder=4)
    ax.scatter(*xy(0), s=63, color=BLUE, zorder=4)
    ax.annotate(
        "Closest\napproach",
        xy=xy(0),
        xytext=(0.75, 0.30),
        color=BLUE,
        arrowprops=dict(arrowstyle="-", color=BLUE),
        ha="center",
    )
    ax.text(
        -0.95, 0.16, "41.5 days", ha="center", color=DARK, weight="bold", fontsize=13
    )
    ax.text(-0.95, -0.12, "per orbit", ha="center", color=GREY)
    ax.text(
        -1.49,
        -1.12,
        "Top view  ·  dots every 3 d  ·  sizes illustrative",
        color=GREY,
        fontsize=9,
    )
    ax.set(xlim=(-1.55, 1.08), ylim=(-1.18, 1.02))


def timing(ax, x, r, sw, p):
    panel(ax, "B", "When did the neutron star pass its companion?")
    ax.axvspan(year(59927), 2027, color="#e9f4f5")
    ax.text(2025, 1.85, "Test", ha="center", color=TEAL, weight="bold")
    n = np.arange(-124, 191)
    seg = 53531.65 + 41.48 * np.floor((x[:, 0] - 53531.65) / 41.48 + 0.5)
    tag = np.floor((seg - 48000) / 365.25)
    runs = [clocks(Pieces(x[tag != k, :6])) for k in np.unique(tag)]
    for j, c, ls, s in [
        (3, GREY, ":", "Steady"),
        (2, RED, "--", "Fast decay"),
        (1, BLUE, "-.", "Slower decay"),
        (0, TEAL, "-", "Free fit"),
    ]:
        xval = year(dates(p[0], n))
        yval = dates(p[j], n) - dates(p[3], n)
        spread = np.std([dates(q[j], n) for q in runs], axis=0) * np.sqrt(len(runs) - 1)
        ax.fill_between(xval, yval - spread, yval + spread, color=c, alpha=0.11, lw=0)
        ax.plot(xval, yval, ls, color=c, label=s, lw=2)
    z = phasing(level(np.vstack([x, r])), p[0])
    a = Days(sw[sw[:, 0] <= 59927])
    w = yearly(Days(sw), p[0], a.ref(p[0]))
    for b, color, mark, name in [
        (z, INK, "o", "Pulses"),
        (w, "#99601c", "s", "Swift flares"),
    ]:
        k = cycles(b[:, 0], *p[0])
        yc = dates(p[0], k) - dates(p[3], k) + b[:, 2]
        ax.errorbar(
            year(b[:, 0]),
            yc,
            yerr=b[:, 3],
            fmt=mark,
            label=name,
            color=color,
            ms=4.7,
            lw=1.1,
            capsize=2,
            mfc="white" if mark == "s" else color,
            zorder=4,
        )
    ax.set(
        ylabel="Days late vs. a steady orbit",
        xlim=(1990, 2027),
        ylim=(-2.45, 2.2),
        xticks=[1992, 1998, 2004, 2010, 2016, 2022, 2026],
    )
    ax.legend(ncol=3, fontsize=9, loc="lower left", columnspacing=1)
    ax.text(
        0.02,
        0.95,
        "Two-year groups  ·  Swift shifted by the early flare lag",
        fontsize=9,
        va="top",
        color=GREY,
        transform=ax.transAxes,
    )


def apparent(ax, v, p, lag, x):
    panel(ax, "C", "The earlier flares predict a timing error")
    n = cycles(v.t - lag, *p)
    phase = (n - np.rint(n)) * p[1]
    xx = []
    yy = []
    model = []
    se = []
    recurrent = []
    torque = stream(level(x[x[:, 5] == 1]), v, p, 5, False, True)
    diff = v.template(p)
    for u in np.arange(-18, 19, 2.0):
        k = (phase >= u - 1) & (phase < u + 1)
        if k.sum() < 4:
            continue
        w = v.w[k]
        yy.append(v.obs[k] @ w / (w @ w))
        o = np.bincount(v.idx[k], w * (v.obs[k] - yy[-1] * w))
        se.append(np.linalg.norm(o) / (w @ w))
        model.append(diff[k] @ w / (w @ w))
        recurrent.append(torque[k] @ w / (w @ w))
        xx.append(w @ (phase[k] * w) / (w @ w))
    ax.axhline(0, color=RED, lw=1.6, ls="--", label="Monitor orbit")
    ax.plot(
        xx, recurrent, color="#85619a", ls="-.", lw=1.7, label="Repeating spin pattern"
    )
    ax.plot(xx, model, color=TEAL, lw=2.6, label="Swift + INTEGRAL")
    ax.errorbar(
        xx,
        yy,
        yerr=se,
        fmt="o",
        color=INK,
        ms=4.5,
        capsize=2,
        zorder=3,
        label="Late Fermi pulses",
    )
    ax.set(
        xlabel="Days from expected flare peak",
        ylabel="Residual frequency (µHz)",
        xlim=(-20, 20),
    )
    ax.set_ylim(-0.63, 0.97)
    ax.legend(
        loc="upper left",
        fontsize=8.25,
        handlelength=1.45,
        handletextpad=0.55,
        borderaxespad=0.3,
    )


def spin(ax, r, p, lag):
    panel(ax, "D", "The apparent spin-up shrinks")
    a = spin_steps(r, p, lag=lag)
    ax.axhline(0, color=GREY, ls=":", lw=1)
    for i, color, label, dx in [
        (3, RED, "As archived", -0.14),
        (5, TEAL, "Re-timed", 0.14),
    ]:
        ax.errorbar(
            a[:, 0] + dx,
            a[:, i] / 10,
            yerr=a[:, i + 1] / 10,
            fmt="o-",
            ms=6,
            color=color,
            lw=1.9,
            label=label,
            capsize=3,
        )
    ax.set(
        xlabel="Days from expected flare peak",
        ylabel="Pulse rate change (10⁻¹² Hz/s)",
        xticks=[-6, -3, 0, 3, 6],
        xlim=(-7.1, 7.1),
        ylim=(-2.85, 2.85),
    )
    ax.legend(loc="lower left", ncol=2, fontsize=9)


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.5,
            "axes.labelcolor": INK,
            "axes.labelpad": 7,
            "xtick.color": GREY,
            "ytick.color": GREY,
            "legend.frameon": False,
            "text.color": INK,
        }
    )
    x, r, sw, *_ = data()
    p = clocks(Pieces(x[:, :6]))
    q, lag = spin_clock(Days(sw[sw[:, 0] <= 59927]))
    fig = plt.figure(figsize=(13, 9.3), facecolor="white")
    fig.text(
        0.065,
        0.945,
        "GX 301−2    /    A neutron star’s motion can look like a change of spin",
        fontsize=20,
        weight="bold",
    )
    fig.text(
        0.065,
        0.903,
        "Two X-ray measurements test how quickly the orbit shrinks. The apparent spin pattern depends on which orbit we remove.",
        fontsize=11.5,
        color=GREY,
    )
    orbit(fig.add_axes([0.055, 0.53, 0.325, 0.297]), lag)
    timing(fig.add_axes([0.45, 0.53, 0.51, 0.297]), x, r, sw, p)
    apparent(fig.add_axes([0.079, 0.115, 0.392, 0.3]), level(r), q, lag, x)
    spin(fig.add_axes([0.57, 0.115, 0.39, 0.3]), r, q, lag)
    fig.text(
        0.065,
        0.022,
        "C–D    Same late Fermi data, different diagnostics. Bars show scatter by orbit with the clocks held fixed. The timing correction leaves the spin direction open.",
        fontsize=9.6,
        color=GREY,
    )
    fig.savefig(HERE / "motion.png", dpi=175)


if __name__ == "__main__":
    main()
