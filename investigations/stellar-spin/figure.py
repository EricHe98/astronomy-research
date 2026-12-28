"""Observed data, forecasts and the actual projected variable-light image."""

import itertools

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from archive import load
from clockfit import MIN, basis
from timing import curvature, evaluate

INK = "#173044"
TEAL = "#097e77"
GOLD = "#c75a20"
BLUE = "#22568b"
GREY = "#597182"
plt.rcParams.update(
    {
        "font.size": 10.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#acbcc3",
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
        "axes.titlesize": 12,
        "legend.fontsize": 9.5,
        "legend.frameon": False,
    }
)


def binned(ax, x, y, turn, bins, color, label):
    means = []
    err = []
    places = []
    for l, h in itertools.pairwise(bins):
        ok = (x >= l) & (x < h)
        if not ok.any():
            continue
        group, ids = np.unique(turn[ok], return_inverse=True)
        if len(group) < 3:
            continue
        v = np.bincount(ids, weights=y[ok]) / np.bincount(ids)
        means.append(v.mean())
        err.append(v.std(ddof=1) / np.sqrt(len(group)))
        places.append(x[ok].mean())
    return ax.errorbar(
        places,
        means,
        yerr=err,
        fmt="o",
        color=color,
        ms=3.6,
        capsize=2,
        elinewidth=1.1,
        label=label,
        zorder=4,
    )


def title(ax, text):
    ax.set_title(text, loc="left", pad=13)
    ax.grid(axis="y", color="#e5edee", lw=0.75)
    ax.set_axisbelow(True)


def stamp(ax):
    with np.load("series.npz") as d:
        target, other = d["H110_xy"]
        v = d["H110_pixels"]
    z = (v[:, 3:33] + 1j * v[:, 33:]).T[4:25]
    b = z.sum(1)
    flux = (b.conj() @ z).real / np.linalg.norm(b)
    pos = flux @ v[:, :2] / sum(flux)
    im = np.zeros((17, 11)) + np.nan
    x, y = v[:, :2].astype(int).T
    im[y, x] = flux
    cm = LinearSegmentedColormap.from_list("light", ["#e1eef1", "#458889", "#003e58"])
    ax.imshow(im, origin="lower", vmin=0, cmap=cm)
    ax.set(xlim=(0.35, 8.65), ylim=(4.2, 10.2))
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    for point, text, xy in [
        (target, "HD 37776", (6.25, 5.2)),
        (other, "Neighbor", (1.8, 9.72)),
    ]:
        ax.scatter(*point, marker="+", c="white", s=114, linewidths=3.5)
        ax.scatter(*point, marker="+", c=INK, s=90, linewidths=1.5, zorder=4)
        ax.annotate(
            text,
            point,
            xy,
            fontsize=9.3,
            ha="center",
            weight="bold",
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 2, "alpha": 0.91},
            arrowprops={"arrowstyle": "-", "color": INK, "lw": 1.1},
        )
    ax.scatter(
        *pos, edgecolors="#ffb663", facecolors="none", s=100, linewidths=2, zorder=5
    )
    ax.set_title("B    Where the dips come from", pad=13, loc="left")
    ax.text(
        0.5,
        -0.10,
        "Sector 110   ·   21″ per pixel",
        ha="center",
        transform=ax.transAxes,
        color=GREY,
        fontsize=9.6,
    )


def profile(ax, f, linear, center):
    title(ax, "A    Nearly eight years apart, the same pattern returns")
    x = np.linspace(-0.16, 0.84, 1800)
    ax.plot(
        x, (basis(x) @ f[0].z).real / 1000, color=TEAL, lw=2.5, label="2018–19 template"
    )
    z = f[2]
    ph = z.phase + linear / MIN
    y = z.flux - z.x[:, 60:] @ z.beta[60:]
    t = np.floor(ph + 0.16)
    binned(
        ax,
        (ph - t)[z.ok],
        y[z.ok] / 1000,
        t[z.ok],
        np.linspace(-0.16, 0.84, 141),
        INK,
        "2026 measurements",
    )
    ax.axvspan(center - 55 / MIN, center + 55 / MIN, color="#ffce8c", alpha=0.45, lw=0)
    ax.set(
        xlim=(-0.16, 0.84),
        ylim=(-9.5, 19.8),
        ylabel="Light change (parts per thousand)",
        xlabel="Rotation phase on the steady clock",
    )
    ax.legend(loc="upper right", ncol=1)
    ax.annotate(
        "Detail in C",
        (center, 10.8),
        (0.188, 14.4),
        fontsize=9,
        color=GOLD,
        arrowprops={"arrowstyle": "->", "color": GOLD},
    )


def detail(ax, f, linear, center, law):
    title(ax, "C    The forecast on the steepest part of the 2018 pattern")
    t = np.linspace(-55, 55, 600)
    z = f[2]
    phi = z.phase + linear / MIN - center
    u = np.floor(phi + 0.5)
    # Remove backgrounds and the other harmonics to show just the timing band.
    y = z.resid + (basis(z.phase)[:, 4:25] @ z.z[4:25]).real
    for delay, c, label, style in [
        (0, TEAL, "Steady", "-"),
        (law, GOLD, "Faster spin", "--"),
    ]:
        scale = (
            np.exp(2j * np.pi * np.arange(5, 26) * (linear + delay) / MIN)
            * f[0].z[4:25]
        )
        r = (scale.conj() @ z.z[4:25]).real / np.linalg.norm(scale) ** 2
        pred = (basis(center + (t + delay) / MIN)[:, 4:25] @ f[0].z[4:25]).real * r
        ax.plot(t, pred / 1000, c=c, lw=2.3, ls=style, label=label)
    binned(
        ax,
        (phi - u)[z.ok] * MIN,
        y[z.ok] / 1000,
        u[z.ok],
        np.linspace(-55, 55, 23),
        INK,
        "2026",
    )
    ax.set(
        xlim=(-55, 55),
        xlabel="Minutes from the predicted steepest slope, steady clock",
        ylabel="Fine structure (parts per thousand)",
    )
    ax.margins(y=0.19)
    ax.legend(loc="lower left", ncol=1)


def clocks(ax, out):
    _, t, _, _, d, _, err, stress, _, _ = out
    title(ax, "D    How early did the pattern arrive?")
    law = curvature(t)
    ax.set_xlim(-6, 11)
    ax.set_ylim(-0.72, 2.53)
    ax.axvline(0, color=TEAL, lw=1.8)
    ax.axvspan(law - 0.32, law + 0.32, color=GOLD, alpha=0.17, lw=0)
    ax.axvline(law, c=GOLD, ls="--", lw=1.8)
    for i, y in enumerate([1.33, 0.18]):
        e = [stress, err[1]][i]
        ax.errorbar(d[i], y, xerr=e, c=INK, fmt="o", capsize=5, ms=6, lw=1.9, zorder=3)
        ax.text(
            -5.5,
            y + 0.28,
            ["Small dips    ", "Broad wave   "][i]
            + f"{d[i]:+.2f} ± {e:.2f}".replace("-", "−"),
            va="bottom",
            fontsize=9.7,
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 1},
        )
    ax.text(
        0,
        2.23,
        "Steady",
        ha="center",
        color=TEAL,
        weight="bold",
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 2},
    )
    ax.text(
        law,
        2.23,
        f"{law:+.2f} min",
        ha="center",
        color=GOLD,
        weight="bold",
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 2},
    )
    ax.set_xlabel("Minutes early relative to the steady clock")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)


if __name__ == "__main__":
    out = evaluate(load())
    f, t, w, lag = out[:4]
    linear = -w[1] * lag[1, 0]
    ls = np.linspace(0, 1, 2401)
    z = (basis(ls)[:, 4:25] @ f[0].z[4:25]).real
    center = ls[np.argmax(abs(np.gradient(z)))]
    fig = plt.figure(figsize=(13, 8.55))
    fig.text(
        0.07,
        0.945,
        "HD 37776    /    No sign of the predicted eight-minute advance",
        fontsize=17.5,
        weight="bold",
    )
    fig.text(
        0.071,
        0.903,
        f"The dips arrived {out[4][0]:.1f} ± {out[7]:.1f} minutes early in 2026. Extending the historical change in rotation rate predicted an advance of {curvature(t):.1f} minutes.",
        fontsize=10.9,
    )
    profile(fig.add_axes([0.077, 0.555, 0.515, 0.245]), f, linear, center)
    stamp(fig.add_axes([0.656, 0.555, 0.313, 0.245]))
    detail(fig.add_axes([0.077, 0.157, 0.515, 0.25]), f, linear, center, curvature(t))
    clocks(fig.add_axes([0.671, 0.157, 0.291, 0.25]), out)
    fig.text(
        0.071,
        0.062,
        "A and C show means with errors across rotations. In B darker pixels contribute more to the narrow signal. The orange circle marks its center.",
        fontsize=9.4,
        color=GREY,
    )
    fig.text(
        0.071,
        0.036,
        "Both forecasts use TESS sectors 6 and 98. Sector 110 tests them. D includes profile differences. The orange band covers coefficient uncertainty only.",
        fontsize=9.4,
        color=GREY,
    )
    fig.savefig("spin.png", dpi=185)
