"""Use measured common-scale channels and bounded systematics, not photon errors."""

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

from ring import M, band, load
from verify import ages, extract_red, lines, stress, totals

blue = "#185fa1"
red = "#ad3518"
ink = "#152944"
teal = "#037567"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titleweight": "bold",
        "axes.titlecolor": ink,
        "axes.labelcolor": ink,
        "text.color": ink,
        "axes.edgecolor": "#798995",
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.spines.right": False,
        "axes.spines.top": False,
    }
)
s = lines()
fig = plt.figure(figsize=(15.5, 8.5), facecolor="white")
fig.text(
    0.028,
    0.946,
    "SN 1987A   /   The fast gas in the southwest brightened",
    weight="bold",
    size=22,
)
fig.text(
    0.029,
    0.899,
    "The same part of the debris glows more strongly in two spectral lines. The slower material near zero velocity does not follow.",
    size=13,
)
grid = fig.add_gridspec(
    2,
    3,
    left=0.035,
    right=0.98,
    bottom=0.155,
    top=0.818,
    wspace=0.22,
    hspace=0.47,
    width_ratios=[0.93, 1.7, 1.35],
)


def field(ax, scale=1.19):
    ax.set(xlim=(-scale, scale), ylim=(-scale, scale), aspect="equal")
    ax.axis("off")
    t = np.linspace(285, 330, 90) * np.pi / 180
    w = M @ np.vstack([np.cos(t), np.sin(t)])
    p = np.hstack([w * 0.68, w[:, ::-1] * 1.08, w[:, 0:1] * 0.68])
    ax.plot(*p, color="#73edf1", lw=1.4)
    ax.text(
        -1.07, 1.0, "N ↑    E ←", fontsize=9, color="white", va="top", weight="bold"
    )
    ax.plot([-0.99, -0.49], [-1, -1], lw=2, c="white")
    ax.text(-0.74, -0.91, "0.5″", ha="center", color="white", size=9)


ax = fig.add_subplot(grid[0, 0])
im = band(load(), 150)[-1]["scene"]
ax.imshow(
    np.arcsinh((im - 0.25) / 2),
    origin="lower",
    extent=[-1.53, 1.53] * 2,
    cmap="magma",
    vmin=0,
    vmax=3.4,
)
field(ax)
ax.set_title("A   Webb · 1.5 µm image", loc="left", pad=10)
ax.text(
    0.5,
    -0.095,
    "2025   /   fixed arc in cyan",
    ha="center",
    transform=ax.transAxes,
    size=10,
)
for j, (i, k, lim, name) in enumerate(
    [(0, 4, 130, "NIRSpec   1.644 µm blend"), (2, 6, 470, "MIRI   5.340 µm iron")]
):
    panel = grid[j, 1].subgridspec(1, 3, wspace=0.04, width_ratios=[1, 1, 0.045])
    for t, index in enumerate((i, k)):
        ax = fig.add_subplot(panel[0, t])
        o = s[index]
        u = o["maps"][0]
        y, x = np.indices((u.shape[0] + 1, u.shape[1] + 1)) - 0.5
        u1, v1 = (
            (o["m"] @ (np.array([x, y]).reshape(2, -1) - o["xy"][:, None]))
            - o["offset"][:, None]
        ).reshape(2, *x.shape)
        mesh = ax.pcolormesh(
            u1,
            v1,
            np.ma.masked_where(~o["valid"], u),
            vmin=0,
            vmax=lim,
            cmap="magma",
            rasterized=True,
        )
        field(ax)
        ax.text(
            0.95,
            0.92,
            str([2022, 2025][t]),
            transform=ax.transAxes,
            color="white",
            size=10,
            ha="right",
            weight="bold",
        )
        if not t:
            ax.set_title(
                ("B" if not j else "E") + "   " + name + "    /    receding gas",
                loc="left",
                pad=10,
            )
    cax = fig.add_subplot(panel[0, 2])
    bar = fig.colorbar(mesh, cax=cax)
    bar.ax.tick_params(labelsize=8)
    bar.set_label("MJy/sr", fontsize=9)
    ax = fig.add_subplot(grid[j, 2])
    ax.set_title(
        ("C" if not j else "F") + "   Spectrum of the same arc", loc="left", pad=10
    )
    ax.axvspan(1200, 3500, color="#e4f1ed", zorder=-2)
    ax.axvline(0, lw=0.8, color="#888")
    ax.axhline(0, lw=0.7, color="#888")
    for l, col, year in [(i, blue, 2022), (k, red, 2025)]:
        q = s[l]
        ax.step(
            q["v"],
            q["arc"][:, 6] * 100 / np.diff(q["v"]).mean(),
            where="mid",
            color=col,
            label=str(year),
            lw=1.65,
        )
    ax.text(2350, 5.53, "fast window", color=teal, ha="center", size=9, va="top")
    ax.set(
        xlim=(-1850, 4100),
        ylim=(-0.49, 5.75),
        ylabel="Flux per 100 km/s",
        xlabel="Velocity relative to SN 1987A (km/s)",
    )
    ax.xaxis.set_major_locator(MultipleLocator(1000))
    ax.legend(frameon=False, loc="upper left", fontsize=9)
ax = fig.add_subplot(grid[1, 0])
ax.set_title("D   Can motion explain the rise?", loc="left", pad=10)
days = ages()
ax.axvline(1, ls="--", lw=1.2, c="#536677")
for y, (i, k, label) in zip([2.25, 1.2], [(0, 4, "1.644 µm"), (2, 6, "5.340 µm")]):
    lo, hi, _ = stress(s[i], s[k], False)
    x = totals(s[k])[0, 6] / totals(s[i])[0, 6]
    coast = extract_red(s[i], days[i] / days[k])[0] / totals(s[i])[0, 6]
    ax.scatter(coast, y, s=60, c=red, marker="x", linewidths=2.1, zorder=3)
    ax.errorbar(x, y, xerr=[[x - lo], [hi - x]], color=teal, capsize=4, fmt="o", lw=2.1)
    ax.text(1.18, y + 0.21, f"{label}     {x:.2f}×", size=10, weight="bold")
ax.scatter(1.0, 0.72, s=60, c=red, marker="x", linewidths=2.1, zorder=3)
ax.text(1.18, 0.72, "Expansion alone", size=9, color=red, va="center")
ax.set(
    xlim=(0.5, 4.5),
    ylim=(0.45, 3),
    yticks=[],
    xticks=[1, 2, 3, 4],
    xlabel="2025 / 2022 fast-window flux",
)
ax.spines["left"].set_visible(False)
fig.text(
    0.033,
    0.052,
    "B, E   Mean above continuum from +1,200 to +3,500 km/s. Common scale per row.     C, F   Flux in 10⁻²³ W/cm² per 100 km/s. Native channels.",
    size=10,
)
fig.text(
    0.033,
    0.024,
    "D   Dots show the measured ratio. Bars span independent 0.05″ shifts and ±10% scales. Crosses assume constant light carried outwards from 1987.",
    size=10,
)
fig.savefig("ring.png", dpi=175)
