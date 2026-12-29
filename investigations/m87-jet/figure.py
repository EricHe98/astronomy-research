"""One figure from the same registered data and hypotheses as the offline replay."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from matplotlib.ticker import MultipleLocator

from profiles import SCALE, X, Y, select, peak
from verify import bridge, color, image, position, reserve, year_scores

ink = "#12283c"
muted = "#425e71"
blue = "#006a84"
red = "#b6381c"
purple = "#7552a2"
gold = "#f5cb5b"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": ink,
        "axes.labelcolor": muted,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.edgecolor": "#bbcad3",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
    }
)
fig = plt.figure(figsize=(12.1, 10.7), facecolor="white")


def head(x, y, s):
    fig.text(x, y, s, weight="bold", fontsize=12.5, va="bottom")


def note(x, y, s):
    fig.text(x, y, s, fontsize=9.4, color=muted, va="top")


def panel(box):
    a = fig.add_axes(box)
    a.grid(axis="y", color="#dfe8ed", linewidth=0.8)
    a.tick_params(length=3.2, labelsize=9)
    return a


def field(ax, i, wide=False):
    z = image(i)
    extent = [
        X.min() - SCALE / 2,
        X.max() + SCALE / 2,
        Y.min() - SCALE / 2,
        Y.max() + SCALE / 2,
    ]
    f = z / z[select("DE" if wide else "DW")].max()
    ax.imshow(
        np.arcsinh(20 * f) / np.arcsinh(20) if wide else f,
        extent=extent,
        origin="lower",
        aspect="equal",
        interpolation="nearest",
        cmap="inferno",
        vmin=0,
        vmax=1,
    )
    ax.set_axis_off()


fig.text(
    0.054,
    0.955,
    "M87   /   A bright patch farther down the jet",
    weight="bold",
    fontsize=22,
)
fig.text(
    0.054,
    0.924,
    "D West shifted outward after 2008. The images alone cannot tell whether one structure made the trip.",
    fontsize=12,
    color=muted,
)
head(0.054, 0.88, "A    Hubble in 2026  ·  F814W")
fig.text(
    0.944,
    0.884,
    "Nucleus off frame to the left      /      Outward along the jet  →",
    ha="right",
    color=muted,
    fontsize=10,
)
a = fig.add_axes([0.054, 0.722, 0.89, 0.15])
field(a, 13, True)
a.set_xlim(2.25, 11.65)
a.set_ylim(-0.68, 0.68)
for x, label in [(2.8, "D East"), (4.16, "D West"), (6.24, "E"), (8.6, "F"), (11, "I")]:
    a.text(
        x,
        0.45,
        label,
        color="white",
        weight="bold",
        ha="center",
        va="center",
        fontsize=10,
    )
a.add_patch(Rectangle((3.68, -0.19), 0.9, 0.40, fc="none", ec="white", lw=1.15))
a.plot([8.87, 9.87], [-0.48] * 2, color="white", lw=2.3)
a.text(9.99, -0.48, "1″  ≈  81 pc", color="white", va="center", fontsize=9)
a.text(2.49, -0.47, "PA 290°", fontsize=8.8, color="white", va="center")
head(0.054, 0.677, "B    D West at common resolution")
head(0.455, 0.677, "C    The smoothed maximum moved outward")
note(0.054, 0.671, "Dashed line at the 2008 maximum")
note(
    0.455,
    0.671,
    "Fixed forecasts from the 2006 red image, with a stop at the 2008 peak",
)
for row, (i, label) in enumerate(
    [
        (40, "2008    Hubble"),
        ("16a", "2016    Hubble"),
        (9, "2022    Hubble"),
        (60, "2026    Webb"),
    ]
):
    a = fig.add_axes([0.054, 0.572 - 0.078 * row, 0.328, 0.075])
    field(a, i)
    a.set_xlim(3.47, 4.61)
    a.set_ylim(-0.115, 0.115)
    a.axvline(position(40)[1], ls=(0, (3, 2)), color="white", lw=1.55)
    a.axvline(position(i)[1], ymin=0, ymax=0.19, lw=2, color="#30ecff")
    a.text(
        0.02,
        0.87,
        label,
        color="white",
        fontsize=8.5,
        transform=a.transAxes,
        va="top",
        bbox={"facecolor": "#100920", "alpha": 0.77, "edgecolor": "none", "pad": 2},
    )
note(
    0.054,
    0.327,
    "Cyan ticks mark peaks. Each strip spans 1.14″\nand uses its own peak as the intensity scale.",
)
a = panel([0.49, 0.359, 0.454, 0.281])
a.set_xlim(1993.5, 2028.5)
a.set_ylim(3.87, 4.255)
a.set_ylabel("Peak distance along jet (arcsec)")
a.xaxis.set_major_locator(MultipleLocator(5))
a.yaxis.set_major_locator(MultipleLocator(0.05))
x0, p0, s0 = position("06i")
x1, p1, s1 = position(40)
for rate, c, style, lab in [
    (8.5, blue, "-", "8.5 mas/yr"),
    (5.7, purple, "--", "5.7 mas/yr"),
    (0, red, ":", "Stays at 2008"),
]:
    start = x0 if rate else x1
    u = np.array([start, position(60)[0]])
    v = (p0 if rate else p1) + (u - start) * rate * 0.001
    a.plot(u, v, ls=style, color=c, lw=1.9, label=lab)
    s = s0 if rate else s1
    a.fill_between(u, v - s, v + s, fc=c, alpha=0.085, lw=0)
for ids, col, symbol, lab in [
    (
        ["95", "06i", 40, "16a", "16w", "17v", 9, 11, 12, 13, 29, 32],
        ink,
        "o",
        "Hubble optical",
    ),
    (["12u", "17u", 51, 53, 54, 55], "#728793", "^", "Hubble UV"),
    ([57, 59, 60], red, "D", "Webb"),
]:
    x, y, s = np.array([position(k) for k in ids]).T
    a.errorbar(
        x,
        y,
        yerr=s,
        fmt=symbol,
        ms=5.7,
        mec="white",
        mew=0.7,
        c=col,
        elinewidth=1.05,
        ecolor=col,
        capsize=2,
        label=lab,
    )
for i in (57, 59, 60):
    a.plot(
        position(i)[0],
        peak(image(i, 0.020), "DW")[0],
        marker="x",
        ms=6,
        mew=1.3,
        color=red,
    )
a.legend(
    frameon=False,
    ncol=2,
    fontsize=8.6,
    loc="upper left",
    handlelength=2.2,
    columnspacing=1.15,
)
note(
    0.455,
    0.32,
    "Bars show peak measurement scales. Shading carries the starting error only.\nRed crosses show Webb maxima without extra smoothing.",
)
head(0.054, 0.245, "D    Could fixed patches trade brightness?")
head(0.555, 0.245, "E    Knot E gives a different answer")
note(0.054, 0.237, "D West  ·  2006 and 2026 ACS templates")
note(0.555, 0.237, "Whole E complex  ·  mean forecast loss")
a = panel([0.092, 0.073, 0.365, 0.122])
ends, blocks, means = list(bridge())[1]
xc = np.arange(len(blocks))
for j, lab, c, marker in [
    (0, "Two fixed", red, "o"),
    (1, "Two moving", blue, "s"),
    (2, "Three fixed", purple, "^"),
]:
    a.scatter(
        xc + (j - 1) * 0.17,
        means[:, j] * 100,
        label=lab,
        c=c,
        s=36,
        marker=marker,
        lw=0,
    )
a.set_xticks(xc, [str(int(x)) for x in blocks], fontsize=8.5)
a.set_xlim(-0.56, 6.56)
a.set_ylim(0, 8.4)
a.set_ylabel("Residual variance (%)", fontsize=9.2)
a.legend(
    loc="lower left",
    bbox_to_anchor=(-0.05, 1.01),
    frameon=False,
    ncol=3,
    columnspacing=0.9,
    handletextpad=0.1,
    fontsize=8.5,
    borderaxespad=0.0,
)
note(
    0.054,
    0.042,
    "Lower is better. The third template uses 2016, so the\nthree-patch comparison skips 2016–17.",
)
a = panel([0.594, 0.073, 0.35, 0.122])
labels = ["−4.4", "0", "+7.2", "+9.6"]
for j, (src, ref, lab, c) in enumerate(
    [
        ("06i", reserve, "2006 red", blue),
        ("06v", color, "2006 visible", purple),
        ("16w", reserve, "2016 red", red),
    ]
):
    z = year_scores(src, ref, "E") * 100
    means = z.mean(axis=0)
    x = np.arange(4) + (j - 1) * 0.21
    a.bar(x, means, 0.185, label=lab, color=c)
    a.errorbar(
        x,
        means,
        yerr=[means - z.min(axis=0), z.max(axis=0) - means],
        fmt="none",
        ecolor=ink,
        capsize=2,
        lw=1,
    )
a.set_xticks(np.arange(4), labels)
a.set_ylim(0, 52)
a.set_ylabel("Residual variance (%)", fontsize=9.2)
a.legend(
    loc="lower left",
    bbox_to_anchor=(-0.055, 1.01),
    frameon=False,
    ncol=3,
    columnspacing=1,
    handlelength=1.2,
    fontsize=8.4,
    borderaxespad=0.0,
)
note(
    0.555,
    0.042,
    "Forecast rate (mas/yr). Bars span the annual range.\nThe preferred rate changes with the starting image.",
)
fig.savefig("jet.png", dpi=190, facecolor="white")
