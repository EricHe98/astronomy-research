"""Observed data, forecasts and the actual projected variable-light image."""

import itertools

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from archive import load
from clockfit import MIN, basis
from timing import curvature, evaluate, histories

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
    title(ax, "D    Arrival times against a steady clock")
    laws, sensitivity = histories(t)
    # Positive O−C means late, the opposite of the advances in timings.csv.
    # Do not draw a continuous extrapolation across unobserved seasons.
    ax.axhline(0, color=TEAL, lw=1.3, ls="--")
    ax.plot([0, 1], [0, 0], 'o', ms=6, color=INK)
    ax.text(.50, 2.1, "Clock anchors", ha='center', color=GREY, fontsize=9)
    ax.errorbar([2], [-d[0]], yerr=stress, color=INK, fmt='o', ms=5, capsize=4)
    ax.text(2, 2.15, "−0.22 ± 1.27", ha='center', color=INK, fontsize=9)
    for model, val, se, color, x in zip(
        ('2011', '2016', '2022'), laws, (None, sensitivity, None),
        (BLUE, '#89579e', GOLD), (2., 1.91, 2.09), strict=True
    ):
        ax.errorbar(x, -val, yerr=se, fmt='D', ms=5, color=color, capsize=4)
        ax.text(1.73 if model != '2022' else 2.21, -val, model, color=color,
                ha='left' if model == '2022' else 'right', va='center', fontsize=9)
    ax.set(xticks=[0,1,2], xticklabels=['2018','2025','2026'],
           ylabel='Observed − calculated (min)', xlim=(-.32,2.78), ylim=(-18,5))
    ax.text(-.17, -15.6, "Earlier arrivals ↓", color=GREY, fontsize=9)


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
        "HD 37776    /    The same sequence of dips after 1,871 turns",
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
        "D shows three historical models anchored to the first two visits. The purple bar varies only the uncertain fourth term. Dates are unevenly spaced.",
        fontsize=9.4,
        color=GREY,
    )
    fig.savefig("spin.png", dpi=185)
