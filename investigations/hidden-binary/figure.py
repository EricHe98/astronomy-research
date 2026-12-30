"""Velocity maps use only the stationary-spectrum subtraction, no moving template restoration."""

from pathlib import Path
import os
import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse
from matplotlib.colors import LinearSegmentedColormap
from calibrate import unpack
from tracks import VEL, GAMMA, profile, signal, fit
from spectra import phase
from verify import K

INK = "#112d46"
MUTED = "#45627a"
TEAL = "#007d78"
RUST = "#b94824"
GOLD = "#ffc959"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": "#b9c9d2",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
    }
)
CM = LinearSegmentedColormap.from_list(
    "lines", ["#483868", "#576b90", "#152e45", "#117275", "#5ec9ad", "#fff7c2"]
)


def text(ax, x, y, s, **kw):
    ax.text(x, y, s, transform=ax.transAxes, **kw)


def label(ax, s, note):
    text(ax, 0, 1.115, s, weight="bold", fontsize=14)
    text(ax, 0, 1.033, note, fontsize=9.8, color=MUTED)


def cartoon(ax):
    label(
        ax,
        "A    How three stars can look like a planet",
        "Illustration · relative sizes from stellar models",
    )
    ax.set_xlim(0, 11)
    ax.set_ylim(0, 5.9)
    ax.axis("off")
    ax.set_aspect("equal", adjustable="box")
    for x, y, r, c in [
        (2.55, 3.08, 2.02, "#fcdfa6"),
        (7.1, 3.08, 0.50, "#ed9743"),
        (9.2, 3.08, 0.16, "#b3422f"),
    ]:
        ax.add_patch(Circle((x, y), r, color=c, zorder=3))
    ax.add_patch(
        Ellipse(
            (7.5, 3.08), 3.40, 1.32, edgecolor=MUTED, facecolor="none", ls="--", lw=1.2
        )
    )
    ax.annotate(
        "",
        xy=(8.21, 3.687),
        xytext=(7.79, 3.73),
        arrowprops=dict(arrowstyle="->", color=MUTED, lw=1.5),
    )
    ax.text(
        2.55, 3.16, "A   Bright star", weight="bold", ha="center", fontsize=12, zorder=5
    )
    ax.text(2.55, 2.62, "Dominates the light", ha="center", zorder=5)
    ax.text(7.1, 4.24, "B", ha="center", weight="bold", color="#ae510a", fontsize=13)
    ax.text(9.2, 4.24, "C", ha="center", weight="bold", color=RUST, fontsize=13)
    ax.text(
        8.06, 5.18, "Proposed eclipsing pair", weight="bold", ha="center", fontsize=11
    )
    ax.text(8.06, 1.85, "3.849 days", ha="center", weight="bold")
    ax.text(
        8.06,
        0.57,
        "We trace B’s lines. Its motion\nlets us estimate C’s mass.",
        ha="center",
        fontsize=10.2,
    )


def curves(ax, series):
    label(
        ax,
        "B    What speed fits the moving lines?",
        "Each curve is scaled to its peak · stationary lines subtract out",
    )
    for color, inst, m, p in series:
        u = signal(m[:, 0])
        speed = np.arange(-60, 60.1, 0.5)
        z = np.vstack(
            [
                profile(p, GAMMA[None, :, None] + h[:, None, None] * u)[0]
                for h in np.array_split(speed, 10)
            ]
        )
        best = z.max(axis=1).clip(min=0)
        best /= best.max()
        best[abs(speed) < 1] = np.nan
        line = fit(p, u)[0]
        ax.plot(speed, best, lw=2.2, color=color, label=f"{inst}  {line:+.1f} km/s")
    ax.scatter(0, 0, s=19, color=INK, clip_on=False, zorder=5)
    ax.axvline(0, color="#8798a3", lw=1, ls=":")
    ax.axvline(K, color="#344b5c", ls="--", lw=1.1)
    ax.text(-57, 0.73, "Reversed motion", fontsize=9.5, color=MUTED)
    ax.text(K + 1.6, 1.04, "locked", fontsize=9, color=INK)
    ax.set_xlim(-60, 60)
    ax.set_ylim(0, 1.16)
    ax.set_ylabel("Relative line match")
    ax.set_xlabel("Signed orbital speed amplitude  (km/s)")
    ax.legend(loc="upper left", frameon=False, fontsize=9.5)
    ax.grid(axis="y", color="#e8ecef")
    ax.set_axisbelow(True)


def picture(ax, note, dates, m, p):
    ph = phase(m[:, 0])
    order = np.argsort(ph)
    mask = (VEL >= -80) & (VEL <= 26)
    # Weighted contrast to all other nights in each band. No period in pixel values.
    numer = power = 0
    for n, g, w in p:
        a = w[:, None]
        numer = numer + a * (n - np.average(n, axis=0, weights=w)) / (1 - a / a.sum())
        power = power + a * g.diagonal()
    corr = numer / np.sqrt(power)
    # Display contrast only. Calibrate each row by its own off-peak-resistant spread.
    z = corr - np.median(corr, axis=1)[:, None]
    z /= 1.4826 * np.median(abs(z), axis=1)[:, None]
    label(ax, note, dates)
    y = np.arange(len(order))
    img = ax.imshow(
        z[order][:, mask],
        extent=(-81, 27, len(order) - 0.5, -0.5),
        cmap=CM,
        aspect="auto",
        interpolation="nearest",
        vmin=-3,
        vmax=5,
    )
    u = signal(m[order, 0])
    ax.scatter(-27.145 - K * u, y, marker="x", s=29, c="#ff9276", lw=1.15)
    ax.scatter(-27.145 + K * u, y, s=47, facecolors="none", edgecolors=INK, lw=3.0)
    ax.scatter(-27.145 + K * u, y, s=47, facecolors="none", edgecolors="white", lw=1.35)
    ax.set_yticks(y, [f"{x:.3f}" for x in ph[order]], fontsize=8)
    ax.set_xlabel("Line-of-sight velocity  (km/s)")
    ax.set_ylabel("Eclipse phase · one visit per row")
    return img


def main():
    os.chdir(Path(__file__).resolve().parent)
    series = []
    for color, name in [(TEAL, "NEID"), (RUST, "APOGEE")]:
        with np.load(name.lower() + ".npz") as d:
            m, p = unpack(d, "base")
            series.append((color, name, m, p))
    fig = plt.figure(figsize=(13.6, 10.6), facecolor="white")
    fig.text(
        0.06,
        0.952,
        "Kepler-1658   /   A faint star moves to the eclipse clock",
        fontsize=22.5,
        weight="bold",
    )
    fig.text(
        0.06,
        0.917,
        "A motion measured in 2024–25 predicts where the star’s absorption lines fall in spectra from 2011 and 2018–19.",
        fontsize=14,
        color=MUTED,
    )
    a, b, c, d = [
        fig.add_axes(q)
        for q in [
            [0.075, 0.585, 0.388, 0.237],
            [0.567, 0.585, 0.399, 0.237],
            [0.075, 0.145, 0.391, 0.275],
            [0.567, 0.145, 0.399, 0.275],
        ]
    ]
    cartoon(a)
    curves(b, series)
    picture(
        c,
        "C    Visible light · the forecast",
        "NEID  2024–25    /    18 visits · optical fit",
        *series[0][2:],
    )
    img = picture(
        d,
        "D    Infrared · the independent test",
        "APOGEE  2011–19    /    11 visits · optical markers unchanged",
        *series[1][2:],
    )
    fig.text(0.075, 0.061, "○  Optical track", fontsize=11, weight="bold")
    fig.text(0.21, 0.061, "×  Reversed", color=RUST, fontsize=11, weight="bold")
    fig.text(
        0.075,
        0.034,
        "Rows are phase-sorted, not evenly spaced in time.",
        color=MUTED,
        fontsize=10,
    )
    cbar = fig.colorbar(
        img,
        cax=fig.add_axes([0.567, 0.070, 0.399, 0.012]),
        orientation="horizontal",
        ticks=[-3, -1, 1, 3, 5],
        extend="both",
    )
    cbar.ax.tick_params(labelsize=8, pad=1)
    cbar.set_label(
        "Cool-line match in units of each row’s robust scatter",
        fontsize=9.5,
        labelpad=2,
    )
    fig.savefig("orbit.png", dpi=185)
    plt.close(fig)


if __name__ == "__main__":
    main()
