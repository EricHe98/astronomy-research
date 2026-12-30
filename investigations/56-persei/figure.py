"""Single, cache-free evidence plate for the close pair and white dwarf."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.ndimage import map_coordinates
from scipy.interpolate import CubicSpline
from calibrate import ROOT, REF
from verify import data, evidence
import pandas as pd
from split import line, FROZEN
import hermes, hubble
from orbit import Fit
from tilt import profile
from aliases import EXT, windows

INK = "#132b42"
BLUE = "#026a87"
RED = "#b14b2e"
GOLD = "#d7972b"
MUT = "#516679"


def title(ax, letter, name):
    ax.set_title(
        letter + "   " + name,
        loc="left",
        color=INK,
        pad=13,
        fontsize=13,
        fontweight="bold",
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=3, color=MUT)
    ax.yaxis.grid(color="#e5eaee", lw=0.7)
    ax.set_axisbelow(True)


def image(ax):
    with np.load(ROOT / "reserve.npz") as f:
        imgs = []
        y, x = np.mgrid[-0.48:0.48:240j, 0.64:-0.64:320j]
        for k in hubble.SETS["2001"]:
            t, ex, *v = f["meta" + k]
            if ex < 100:
                continue
            z = f[k].astype(float)
            ctr, _ = hubble.center(z)
            u, w = np.linalg.solve(
                np.array(v).reshape(2, 2), np.stack([x, y]).reshape(2, -1) * 1000
            )
            imgs.append(
                map_coordinates(z / ex, [ctr[1] + w, ctr[0] + u], order=1).reshape(
                    x.shape
                )
            )
    z = np.median(imgs, axis=0)
    title(ax, "A", "The inner system in ultraviolet light")
    ax.imshow(
        np.arcsinh(np.clip(z, 0, 10) / 0.075),
        origin="lower",
        cmap="magma",
        extent=[0.64, -0.64, -0.48, 0.48],
        aspect="equal",
    )
    ax.set_axis_off()
    kw = dict(color="white", fontsize=10, weight="bold")
    ax.annotate(
        "Bright source\n(inner pair unresolved)",
        xy=(0, 0),
        xytext=(0.58, 0.27),
        arrowprops=dict(arrowstyle="-", color="white", shrinkB=18),
        **kw,
    )
    ax.annotate(
        "White dwarf",
        xy=(-0.382, 0.170),
        xytext=(-0.16, -0.13),
        arrowprops=dict(arrowstyle="-", color="white", shrinkB=14),
        **kw,
    )
    ax.plot([0.55, 0.35], [-0.32, -0.32], lw=2, c="white")
    ax.text(0.55, -0.41, "0.2″ · 8.5 au", color="white", fontsize=9)
    ax.text(-0.58, -0.41, "F170W · 2001   N↑ E←", ha="right", color="white", fontsize=9)


def orbit(ax, v):
    title(ax, "B", "Gaia line widths favor a 16.8-day orbit")
    p = FROZEN[0]
    phase = ((v.mjd.values - REF) / p[0] - p[2]) % 1
    xx = np.linspace(0, 1, 501)
    ax.plot(
        xx,
        abs(line(REF + (xx + p[2]) * p[0], p)),
        lw=2.4,
        color=BLUE,
        label="16.8-day fit",
    )
    ax.vlines(phase, v.catalogue6, v.separation, lw=0.9, colors="#cbbfba", zorder=1)
    ax.scatter(
        phase,
        v.catalogue6,
        c=RED,
        marker="x",
        s=36,
        lw=1.4,
        label="6.4-day prediction at each visit",
    )
    ax.scatter(
        phase,
        v.separation,
        facecolor=INK,
        edgecolor="white",
        lw=0.8,
        s=36,
        zorder=4,
        label="23 profile measurements",
    )
    ax.set(
        xlabel="Phase from periastron in the 16.8-day fit",
        ylabel="Inferred separation (km/s)",
        xlim=(-0.025, 1.025),
        ylim=(-2, 56),
    )
    ax.legend(
        loc="upper center", ncol=2, fontsize=8.6, frameon=False, columnspacing=1.0
    )


def herm(ax, c):
    title(ax, "C", "The ground spectra test the prediction")
    z = c.mean(axis=0)
    x = np.arange(-130, 131)
    i = abs(x + 30) <= 36
    ax.plot(x[i], z[1, i], color=MUT, lw=1.5, label="2013 · narrow")
    ax.scatter(
        x[i][::2], z[2, i][::2], color=INK, s=15, label="2014 · broader", zorder=4
    )
    mu = hermes.profile(z)[0][0]
    # Transfer from the observed 2013 shape using each model's change
    # in split variance. Equal-strength pair, clipping negative changes
    # at zero (conservative for the 6.40 d shape).
    for p, col, ls in zip(FROZEN[:2], [BLUE, RED], ["-", "--"]):
        a, b = line(EXT, p)
        delta = np.sqrt(max(b * b - a * a, 0))
        xp = x[i]
        f = CubicSpline(x, z[1])
        wave = 0.5 * (f(xp - mu - delta / 2) + f(xp - mu + delta / 2))
        ax.plot(xp, wave, color=col, lw=2.2, ls=ls, label=f"{p[0]:.1f} d → 2014")
    ax.set(
        xlabel="Velocity relative to the solar template (km/s)",
        ylabel="Mean line correlation",
        ylim=(-0.07, 0.425),
    )
    ax.legend(ncol=2, frameon=False, fontsize=9, loc="upper right")


def costs(ax):
    title(ax, "D", "The white dwarf’s mass is still uncertain")
    d, h, _, _ = data()
    f = Fit(d, h)
    best = f.fit()
    u = pd.read_csv(ROOT / "hip.csv")
    masses = np.r_[
        0.40,
        0.42,
        0.443,
        0.46,
        0.48,
        0.50,
        0.515,
        0.53,
        0.54,
        0.56,
        0.58,
        0.60,
        0.62,
        0.65,
        0.68,
        0.70,
    ]
    for label, col, s, g in [
        ("Hubble + Gaia", BLUE, "-", None),
        ("Also Hipparcos", RED, "--", u),
    ]:
        base = profile(f, best, u=g)[0][0]
        ys = np.array([profile(f, best, mass=m, u=g)[0][0] - base for m in masses])
        ax.plot(masses, ys, color=col, lw=2, ls=s, label=label)
    ax.axvline(0.443, color=MUT, lw=1.2, ls=":")
    ax.axvline(0.53, color=MUT, lw=1.2, ls=":")
    ax.text(0.447, 10.5, "Published\n0.443", color=MUT, fontsize=9)
    ax.text(0.534, 10.5, "Test\n0.53", color=MUT, fontsize=9)
    ax.set(
        xlim=(0.395, 0.705),
        ylim=(-0.3, 16),
        ylabel="Extra χ² after refitting the orbit",
        xlabel="White dwarf mass (Suns)",
    )
    ax.legend(loc="upper right", frameon=False, fontsize=9)


def render():
    with plt.rc_context(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.5,
            "axes.labelcolor": INK,
            "xtick.color": MUT,
            "ytick.color": MUT,
            "axes.edgecolor": "#9cabb7",
        }
    ):
        fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(13.5, 9.4))
        fig.subplots_adjust(
            left=0.074, right=0.967, bottom=0.145, top=0.84, wspace=0.23, hspace=0.46
        )
        fig.text(
            0.063,
            0.935,
            "56 Persei  /  Is the brightest point actually two stars?",
            fontsize=22,
            weight="bold",
            color=INK,
        )
        fig.text(
            0.064,
            0.892,
            "Probable close pair   ·   A second telescope saw the predicted broadening. Neither ground spectrum shows two separate peaks.",
            color=MUT,
            fontsize=11.2,
        )
        C, _, v = evidence()
        image(a)
        orbit(b, v)
        herm(c, C)
        costs(d)
        r = windows(v)
        fig.text(
            0.064,
            0.06,
            "Next test   /   22 → 26 January 2027, 00 UTC",
            fontsize=12,
            color=INK,
            weight="bold",
        )
        fig.text(
            0.064,
            0.028,
            "Velocity separation in km/s. Ranges show sensitivity to orbital fits and published errors, not confidence intervals.",
            fontsize=9.6,
            color=MUT,
        )
        for left, col, label, lo, hi in [
            (0.426, BLUE, "16.8 d", 2, 3),
            (0.711, RED, "6.4 d", 5, 6),
        ]:
            fig.text(
                left,
                0.06,
                f"{label}     {r[21,lo]:.0f}–{r[21,hi]:.0f}  →  {r[25,lo]:.0f}–{r[25,hi]:.0f}",
                color=col,
                fontsize=12,
                weight="bold",
            )
        fig.savefig(ROOT / "orbit.png", dpi=175, facecolor="white")
        plt.close(fig)


if __name__ == "__main__":
    render()
