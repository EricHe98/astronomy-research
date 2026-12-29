"""Rebuild the evidence figure from the bundled counts."""

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from matplotlib.colors import SymLogNorm
from matplotlib.patches import Circle
from scipy.ndimage import gaussian_filter
import numpy as np
from models import (
    ROOT,
    T0,
    DAY,
    X,
    cov,
    curve,
    pred,
    forecast,
    linfit,
    history,
    sample,
    binned,
    published,
)
from tests import image_check
from clocks import P, frames, cut

ink = "#1b3040"
blue = "#00768a"
red = "#c75027"
gold = "#9e6a00"
grey = "#637381"
purple = "#76529b"
mpl.rcParams.update(
    {
        "font.size": 10,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#bdcbd0",
        "xtick.color": grey,
        "ytick.color": grey,
        "axes.titleweight": "bold",
        "axes.titlesize": 12,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "font.family": "DejaVu Sans",
    }
)


def year(n):
    return 2000 + (T0 + pred(np.asarray(n)) / DAY - 51544.5) / 365.25


def title(ax, s):
    ax.set_title(s, loc="left", pad=10)
    ax.grid(axis="y", color="#e1e7eb", lw=0.7)
    ax.set_axisbelow(True)


def mark(ax, d, y, err, c, marker, label=None):
    ax.errorbar(
        year(d.cycle),
        y,
        yerr=err,
        fmt=marker,
        ms=5.8,
        mec="white",
        mew=0.65,
        color=c,
        ecolor=mpl.colors.to_rgba(c, 0.68),
        elinewidth=1.05,
        capsize=2,
        label=label,
        zorder=5,
    )


def modern(ax, pn, nu):
    title(ax, "A    When the neutron star came back into view")
    n = np.linspace(8500, 11100, 400)
    x = year(n)
    # XMM-only fit. Show the uncertainty in its extrapolation.
    b, v, _ = linfit(
        X(pn.cycle), np.asarray(pn.lag) + curve(pn.cycle), cov(pn.mjd, pn.sigma, 15, 15)
    )
    estimate = X(n) @ b - curve(n)
    err = np.sqrt(np.diag(X(n) @ v @ X(n).T))
    uncert = np.sqrt(np.diag(published(n)))
    ax.fill_between(x, -uncert, uncert, color=ink, alpha=0.055, lw=0)
    ax.fill_between(x, estimate - err, estimate + err, color=red, alpha=0.10, lw=0)
    ax.plot(x, estimate, color=red, lw=1.5, label="2024–25 XMM fit (±1σ)")
    ax.axhline(0, color=ink, lw=1.25, ls="--", label="Published shrinking orbit")
    mark(ax, pn, pn.lag, pn.sigma, red, "o", "XMM-Newton")
    mark(ax, nu, nu.lag, nu.sigma, blue, "D", "NuSTAR")
    ax.set(
        ylim=(-95, 106),
        xlim=(2023.33, 2025.95),
        ylabel="Seconds late relative to Ponti et al.",
    )
    ax.set_xticks(
        [2023.5, 2024, 2024.5, 2025, 2025.5],
        ["Jul 2023", "Jan 2024", "Jul 2024", "Jan 2025", "Jul 2025"],
    )
    ax.legend(loc="upper left", ncol=2, columnspacing=1, handlelength=2)
    ax.text(
        0.98,
        0.04,
        "Bars show timing error. Seasonal shifts of 15–30 s can affect many points at once.",
        transform=ax.transAxes,
        ha="right",
        fontsize=8.7,
        color=grey,
    )
    ax.text(2025.88, 22, "Later", ha="right", color=grey, fontsize=9)
    ax.text(2025.88, -13, "Earlier", ha="right", color=grey, fontsize=9)


def image(ax):
    z, _, _ = image_check()
    f = gaussian_filter(z.mean(axis=0), 1.4) * 1000
    im = ax.imshow(
        f,
        origin="lower",
        extent=(-142.5, 142.5, -142.5, 142.5),
        cmap="magma",
        norm=SymLogNorm(linthresh=0.6, vmin=-1.4, vmax=f.max()),
    )
    ax.set_title("B    Where the new light appeared", loc="left", pad=10)
    ax.add_patch(Circle((0, 0), 30, fill=False, ec="white", lw=1.1))
    ax.text(0, -40, "AX J1745.6−2901", ha="center", va="top", color="white", fontsize=9)
    ax.plot(-63.5, 47.8, marker="+", color="white", ms=10)
    ax.text(-108, 64, "MAXI", color="white", fontsize=8)
    ax.plot([47, 107], [-90, -90], color="white", lw=2)
    ax.text(77, -84, "1 arcmin", ha="center", color="white", fontsize=8.3)
    ax.text(105, 92, "N ↑   E ←", ha="right", color="white", fontsize=9)
    ax.set(xlim=(-118, 118), ylim=(-108, 108), xticks=[], yticks=[])
    ax.set_xlabel("NuSTAR  •  after minus before", fontsize=9)
    cb = ax.figure.colorbar(im, ax=ax, shrink=0.84, pad=0.035, ticks=[-1, 0, 1, 5, 20])
    cb.set_ticks([-1, 0, 1, 5, 20], labels=["−1", "0", "1", "5", "20"])
    cb.set_label("10⁻³ counts / s per 5″ cell", fontsize=8)
    cb.ax.tick_params(labelsize=8)


def light(ax, stem, n, colour, label):
    r, v = next((r, v) for r, v in frames(stem) if r["start"] < pred(n) < r["end"])
    org, w = cut(r, v, pred(n))
    from clocks import measure

    s = measure(w)
    assert s and s["sustain"]
    t = np.arange(-120, 181, 10)
    i = t + 650
    y = np.diff(np.r_[0, np.cumsum(w[1])][i])
    e = np.diff(np.r_[0, np.cumsum(w[0])][i])
    u = t + org + 650 - pred(n)
    h = s["high"] - s["low"]
    ax.errorbar(
        u[:-1] + 5,
        (y / e - s["low"]) / h,
        np.sqrt(y + 0.75) / e / h,
        fmt="o",
        ms=3.8,
        color=colour,
        elinewidth=0.85,
        alpha=0.94,
        label=label,
    )
    at = org + s["step"] - pred(n)
    ax.plot([u[0], at, at, u[-1]], [0, 0, 1, 1], color=colour, lw=1.4, alpha=0.84)


def edges(ax):
    title(ax, "C    NuSTAR saw a later return")
    ax.axvline(0, lw=1.1, ls="--", color=ink)
    light(ax, "nustar", 9466, blue, "8 Apr 2024")
    light(ax, "nustar", 10870, purple, "9 Aug 2025")
    ax.text(4, 1.98, "Published time", fontsize=8.6, va="top", color=ink)
    ax.legend(loc="upper left", handletextpad=0.3)
    ax.set(
        xlim=(-120, 180),
        ylim=(-0.72, 2.1),
        xlabel="Seconds from predicted return",
        ylabel="Fraction of fitted rate change",
    )


def full(ax, d, past):
    title(ax, "D    A longer view of the clock")
    n = np.linspace(-21650, 11200, 500)
    yr = year(n)
    u = curve(n)
    ax.axhline(0, lw=1, ls=":", color=grey, label="2015 period held fixed")
    uncert = np.sqrt(np.diag(published(n)))
    ax.fill_between(yr, u - uncert, u + uncert, color=ink, alpha=0.055, lw=0)
    ax.plot(yr, u, c=ink, lw=1.35, ls="--", label="Ponti et al. (shrinking)")
    for tag, col, name in [("all", gold, "Straight fit through 2015")]:
        val, V = forecast(n, tag)
        band = np.sqrt(np.diag(V))
        ax.plot(yr, val + u, c=col, lw=1.3, label=name)
        ax.fill_between(yr, val + u - band, val + u + band, color=col, alpha=0.09, lw=0)
    h = history()
    mark(
        ax,
        h,
        (h.egress - T0) * DAY - P * h.cycle,
        np.hypot(15, h.error_s),
        grey,
        "o",
        "1994–2015",
    )
    for v, c, m, name in [(past, purple, "s", "2019–20"), (d, blue, "D", "2023–25")]:
        b = binned(v)
        mark(ax, b, curve(b.cycle) + b.lag, np.hypot(15, b.sigma), c, m, name)
    ax.set(
        xlim=(1993, 2027),
        ylim=(-332, 145),
        xlabel="Year",
        ylabel="Seconds from the 2015 reference clock",
    )
    ax.legend(loc="lower right", fontsize=8.4, handlelength=1.7, labelspacing=0.32)


def main():
    pn = sample(["discovery", "later"])
    nu = sample(["nustar"])
    d = sample(["discovery", "later", "nustar"])
    past = sample(["past", "pastnu"])
    fig = plt.figure(figsize=(13.4, 9.2), facecolor="white")
    fig.text(
        0.064,
        0.944,
        "The eclipses slipped by about a minute",
        fontsize=23,
        weight="bold",
    )
    fig.text(
        0.064,
        0.904,
        "AX J1745.6−2901    /    Two X-ray observatories see the drift. Its physical cause remains open.",
        fontsize=12,
        color=grey,
    )
    top = fig.add_gridspec(
        1,
        2,
        left=0.072,
        right=0.969,
        top=0.83,
        bottom=0.531,
        width_ratios=(1.72, 1),
        wspace=0.16,
    )
    bottom = fig.add_gridspec(
        1, 2, left=0.072, right=0.957, top=0.399, bottom=0.103, wspace=0.24
    )
    modern(fig.add_subplot(top[0]), pn, nu)
    image(fig.add_subplot(top[1]))
    edges(fig.add_subplot(bottom[0]))
    full(fig.add_subplot(bottom[1]), d, past)
    fig.text(
        0.072,
        0.022,
        "A, C   Relative to the published curved clock.     D   Relative to a constant 30,063.6292 s interval. New points in D are half-year medians.",
        fontsize=9,
        color=grey,
    )
    fig.savefig(ROOT / "eclipses.png", dpi=172)
    plt.close(fig)


if __name__ == "__main__":
    main()
