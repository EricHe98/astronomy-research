"""Draw only from compact, replayable evidence."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
from matplotlib.ticker import ScalarFormatter

from analysis import read
from power import P, fixed, linked, mass
from search import alpha, orient, outer
from constraints import multi
from waves import F, terms, tess

INK = "#183247"
TEAL = "#007975"
ORANGE = "#bd4a20"
OCHRE = "#f5d6c0"
BLUE = "#386aab"
PALE = "#d0dff2"
GREY = "#627486"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "axes.edgecolor": "#adbdc8",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": "#e1e8eb",
        "grid.linewidth": 0.75,
        "legend.frameon": False,
    }
)


def title(ax, letter, name, sub):
    ax.text(
        0,
        1.14,
        letter + "   " + name,
        transform=ax.transAxes,
        fontsize=13.6,
        weight="bold",
    )
    ax.text(0, 1.045, sub, transform=ax.transAxes, fontsize=10, color=GREY)


def bounds(ax):
    tab = np.loadtxt("limits.csv", delimiter=",", skiprows=1)
    p = tab[:, 0]

    def convert(z):
        return mass(p, z)

    anyplane = convert(tab[:, 5])
    sameplane = convert(np.max(tab[:, 6:8], axis=1))
    ax.set_xscale("log")
    ax.fill_between(p, convert(tab[:, 2]), anyplane, color=PALE)
    ax.plot(p, anyplane, c=BLUE, lw=1.7, label="Any orientation")
    ax.plot(p, sameplane, c=TEAL, lw=1.7, label="In b’s plane, either direction")
    ax.axhline(20, c=ORANGE, ls="--", lw=1.5)
    ax.scatter([P], [20], c=ORANGE, s=60, edgecolor="white", zorder=4)
    ax.annotate(
        "20 Jupiters at 219 d",
        (P, 20),
        xytext=(436, 24.4),
        color=ORANGE,
        weight="bold",
        fontsize=10,
        arrowprops={"arrowstyle": "-", "color": ORANGE},
        bbox={"fc": "white", "ec": "none", "pad": 1.0},
    )
    ax.text(375, 32, "← Annual blind spot", color=BLUE, fontsize=10)
    ax.text(55, 2.0, "Blue band spans variant cuts", color=BLUE, fontsize=9.3)
    ax.legend(
        loc="upper right", fontsize=9.3, ncol=1, handlelength=1.7, labelspacing=0.2
    )
    ax.set(
        xlim=(48, 1600),
        ylim=(0, 43),
        ylabel="Working ceiling (Jupiter masses)",
        xlabel="Trial orbital period (days, log scale)",
    )
    ax.set_xticks([50, 80, 120, 180, 260, 365, 550, 900, 1500])
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.minorticks_off()
    title(
        ax,
        "A",
        "What could hide around 51 Eridani?",
        "Circular, dark companions  ·  pointwise ceilings across analysis variants",
    )


def ellipse(ax, a, rv):
    r = fixed(a, a[:, 7] - outer(a)[0])
    ang = np.linspace(0, 2 * np.pi, 500)
    m = np.c_[np.cos(ang), np.sin(ang)]
    track = m @ r["coef"].reshape(2, 2)
    hypothetical = alpha(P, 20) * m @ linked()[:, 0].reshape(2, 2)
    # All paths are centered on their geometric midpoint. A constant sky
    # offset is absorbed in the fitted coordinates, including the e term.
    row = multi(a, a[:, 7] - outer(a)[0], rv, P, ecc=.85)[-1]
    node, inc, omega = np.deg2rad(row[3:6])
    axes = orient(node, np.cos(inc), omega).reshape(2, 2)
    eccentric = alpha(P, 20) * (m * [1., np.sqrt(1-.85**2)]) @ axes
    # Draw the fixed-basis perturbation disk at either end of the major axis.
    # The same operator-norm limit applies to all phases, not independently.
    ax.axhline(0, c=GREY, lw=0.7)
    ax.axvline(0, c=GREY, lw=0.7)
    a0 = track[np.argmax(np.linalg.norm(track, axis=1))]
    for sign in [-1, 1]:
        ax.add_patch(
            Circle(
                sign * a0[::-1], max(r["radii"]), fc=PALE, alpha=0.44, ec=BLUE, lw=0.8
            )
        )
    ax.plot(*hypothetical[:, ::-1].T, color=ORANGE, ls="--", lw=2)
    ax.plot(*track[:, ::-1].T, color=BLUE, lw=2.4)
    ax.plot(*eccentric[:, ::-1].T, color=TEAL, ls=":", lw=2.2)
    ax.text(0, -.366, "Same mass, tilted, e = 0.85", color=TEAL, ha="center", fontsize=9.5)
    ax.text(
        0.0, 0.355, "20 Jupiters, circular in b’s plane", color=ORANGE, ha="center", fontsize=9.5
    )
    ax.annotate(
        "Gaia fit",
        (-0.067, 0.031),
        xytext=(-0.06, 0.165),
        color=BLUE,
        ha="center",
        fontsize=10,
        weight="bold",
        arrowprops={"arrowstyle": "-", "color": BLUE},
    )
    ax.set(
        xlim=(0.43, -0.43),
        ylim=(-0.38, 0.41),
        xlabel="East offset (mas)",
        ylabel="North offset (mas)",
        aspect="equal",
    )
    title(
        ax,
        "B",
        "The star’s 219-day path",
        "Centered paths  ·  blue fit assumes a circle",
    )


def velocities(ax, d):
    v = d["rv"]
    k = v[:, 3] == 0
    t, y, s = v[:, :3].T
    a = np.c_[np.ones(len(t)), terms(t)]
    coeff = np.linalg.lstsq(a[k], y[k], rcond=None)[0]
    phase = (t * F) % 1
    phi = np.linspace(0, 1, 501)
    ax.axhline(0, c=GREY, ls="--", lw=1.4, label="Constant velocity")
    ax.plot(phi, terms(phi, 1) @ coeff[1:], color=TEAL, lw=2.6, label="Sine fit")
    for use, clr, mark, lab in [
        (k, TEAL, "o", "48 used"),
        (~k, GREY, "x", "5 flagged"),
    ]:
        ax.errorbar(
            phase[use],
            y[use] - coeff[0],
            s[use],
            fmt=mark,
            color=clr,
            ecolor=clr,
            alpha=0.85,
            capsize=1.8,
            ms=4.7,
            elinewidth=1.0,
            label=lab,
        )
    ax.set(
        xlim=(0, 1),
        ylim=(-1.85, 1.95),
        ylabel="Velocity relative to mean (km/s)",
        xlabel="Phase of Gaia’s 1.85266-day cycle",
    )
    ax.legend(loc="upper center", ncol=2, fontsize=9.2, columnspacing=1.7)
    title(
        ax,
        "C",
        "Gaia sees a much faster rhythm",
        "2014–20  ·  formal velocity errors  ·  positive means receding",
    )


def brightness(ax, d):
    rows, b, _, _ = tess(d, False)
    phi = np.linspace(0, 1, 501)
    ax.axhline(0, c=GREY, lw=1.4, ls="--")
    ax.plot(phi, terms(phi, 1) @ b, color=INK, lw=2.1, label="2018 + 2020 prediction")
    for row, clr, mark, lab, shift in zip(
        rows[2:],
        [TEAL, ORANGE],
        ["o", "s"],
        ["2025–26", "Nov 2026"],
        [-0.006, 0.006],
        strict=True,
    ):
        t, y, x, n, _fit, _ = row
        z = np.c_[x, terms(t)]
        coef = np.linalg.lstsq(z * np.sqrt(n[:, None]), y * np.sqrt(n), rcond=None)[0]
        r = y - x @ coef[:-2]
        ax.plot(phi, terms(phi, 1) @ coef[-2:], color=clr, lw=1.1, ls=":")
        centers = []
        mu = []
        err = []
        for j in range(14):
            ok = np.floor(((t * F) % 1) * 14) == j
            # Average within observing day before computing uncertainty.
            days = np.floor(t[ok])
            m = np.array(
                [
                    np.average(r[ok][days == i], weights=n[ok][days == i])
                    for i in np.unique(days)
                ]
            )
            centers.append((j + 0.5) / 14 + shift)
            mu.append(m.mean())
            err.append(m.std(ddof=1) / np.sqrt(len(m)))
        ax.errorbar(
            centers,
            mu,
            err,
            fmt=mark,
            ms=4.4,
            capsize=2,
            elinewidth=1.2,
            c=clr,
            label=lab,
        )
    ax.set(
        xlim=(0, 1),
        ylim=(-2.95, 3.35),
        xlabel="Phase of Gaia’s 1.85266-day cycle",
        ylabel="TESS light change (parts per thousand)",
    )
    ax.legend(
        loc="upper center", ncol=3, columnspacing=1.0, fontsize=9, handlelength=1.4
    )
    title(
        ax,
        "D",
        "TESS sees it years later",
        "Other modes removed  ·  bars from days  ·  dotted lines refit each sector",
    )


if __name__ == "__main__":
    fig = plt.figure(figsize=(14.0, 10.3), facecolor="white")
    fig.text(
        0.073,
        0.955,
        "51 Eridani   /   Which motions need another planet?",
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.074,
        0.918,
        "A heavy body is harder to hide on a circular orbit than a stretched, tilted one. The short velocity wave also appears in starlight.",
        fontsize=12.3,
        color=GREY,
    )
    a = np.vstack([read(), read(False)])
    d = np.load("checks.npz")
    bounds(fig.add_axes([0.075, 0.552, 0.537, 0.267]))
    ellipse(fig.add_axes([0.682, 0.552, 0.282, 0.267]), a, d["rv"])
    velocities(fig.add_axes([0.075, 0.126, 0.395, 0.263]), d)
    brightness(fig.add_axes([0.565, 0.126, 0.402, 0.263]), d)
    fig.text(
        0.075,
        0.031,
        "Gaia DR4  •  TESS SPOC  •  Orbits after Balmer et al. (2026)  •  Phase zero at JD 2455197.5 TCB  •  The 1.85-day signal does not identify a planet.",
        fontsize=10.2,
        color=GREY,
    )
    fig.savefig("orbits.png", dpi=175)
