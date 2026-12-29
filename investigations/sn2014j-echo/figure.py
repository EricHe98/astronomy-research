"""Render HST difference images, predictions and field comparisons from the same replay inputs."""

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import AsinhNorm, LinearSegmentedColormap
from matplotlib.patches import Circle

from echo import (
    EARLY,
    STEP,
    angular_test,
    controls,
    differ,
    estimate,
    median,
    radius,
    samples,
)
from verify import load

DARK = "#132839"
B = "#006f80"
R = "#b84226"
GRAY = "#536273"


def stamp(ax, d, center, day, label, sub):
    from matplotlib import patheffects as pe

    palette = LinearSegmentedColormap.from_list(
        "echo",
        [
            (0, "#396992"),
            (0.19, "#1c395b"),
            (0.37, "#0c1b2e"),
            (0.49, "#151c2e"),
            (0.615, "#724132"),
            (0.74, "#f19544"),
            (0.88, "#ffe488"),
            (1, "#fffde7"),
        ],
    )
    ex = np.array([-12 - STEP / 2, 12 + STEP / 2] * 2) - np.repeat(center, 2)
    image = ax.imshow(
        d,
        origin="lower",
        extent=ex,
        cmap=palette,
        norm=AsinhNorm(linear_width=1.8, vmin=-4, vmax=12),
        interpolation="nearest",
    )
    ax.set_facecolor("#495664")
    ax.set(xlim=(3.26, -3.26), ylim=(-3.26, 3.26), xticks=[], yticks=[])
    ax.set_title(label, loc="left", fontsize=12, weight="bold", pad=9)
    ax.add_patch(Circle((0, 0), 0.29, color="#0a1528", zorder=3))
    ax.plot(0, 0, "+", color="white", ms=8, mew=1, zorder=4)
    # Show each model on short radial extensions only. Keep the actual arc clear.
    for z, color in [(228, "#71fff2"), (330, "#ffab96")]:
        for start, stop in [(39, 57), (173, 191)]:
            u = np.deg2rad(np.linspace(start, stop, 100))
            a = radius(z, day)
            ax.plot(
                a * np.sin(u),
                a * np.cos(u),
                lw=1.8,
                c=color,
                path_effects=[pe.withStroke(linewidth=3.2, foreground="#142031")],
            )
    ax.text(
        0.95,
        0.94,
        sub,
        transform=ax.transAxes,
        ha="right",
        va="top",
        color="white",
        size=10,
        bbox={"facecolor": "#081525", "edgecolor": "none", "pad": 3, "alpha": 0.88},
    )
    ax.plot([-1.82, -2.82], [-2.79, -2.79], color="white", lw=2)
    ax.text(
        -2.32,
        -2.56,
        "1″",
        ha="center",
        color="white",
        fontsize=10,
        path_effects=[pe.withStroke(linewidth=2.5, foreground="#122338")],
    )
    return image


def field(ax, d, cc, day, k, layer, title):
    r = radius(layer, day)
    grid = np.arange(-52, 71) * 0.01 + r
    a, b = samples(d, grid, cc)
    keep = np.isfinite(a[0] - b[0]).mean(1) >= 0.7
    q = np.where(keep, median((a - b)[0], 1), np.nan)
    v = []
    for c in np.array_split(controls(cc), 12):
        a, b = samples(d, grid, c)
        diff = a - b
        v.extend(np.where(np.isfinite(diff).mean(2) >= 0.7, median(diff, 2), np.nan))
    lo, hi = np.nanpercentile(v, [2.5, 97.5], axis=0)
    shift = radius(330, day) - r
    ax.fill_between(grid, lo, hi, facecolor="#dce3eb", alpha=0.9)
    ax.axhline(0, c="#8594a3", lw=0.6)
    ax.axvspan(r - 0.12, r + 0.12, color=B, alpha=0.10)
    ax.axvline(r, c=B, ls="--", lw=1.2)
    ax.axvline(r + shift, c=R, ls=":", lw=1.6)
    ax.plot(grid, q, color=DARK, lw=1.65)
    ax.set(
        xlim=(grid.min(), grid.max()),
        ylim=(-2.58, 4.30),
        yticks=[-2, 0, 2, 4],
        xlabel="Radius (arcsec)",
    )
    ax.set_title(title, loc="left", weight="bold", size=11.6, pad=9)
    ax.text(
        0.965,
        0.92,
        k,
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=9.7,
        color=DARK,
        bbox={"fc": "white", "ec": "none", "pad": 1.2, "alpha": 0.9},
    )
    tidy(ax)


def tidy(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#acbcc7")
    ax.tick_params(colors=GRAY, labelsize=9)


def main():
    _, im, cc, t = load()
    plt.rcParams.update(
        {
            "font.size": 10.5,
            "text.color": DARK,
            "axes.labelcolor": DARK,
            "axes.titlecolor": DARK,
            "font.family": "DejaVu Sans",
            "axes.linewidth": 0.7,
        }
    )
    f = plt.figure(figsize=(14.5, 10.6), facecolor="white")
    f.text(
        0.055,
        0.947,
        "SN 2014J  /  A flash of light traces dust across M82",
        weight="bold",
        fontsize=22,
    )
    f.text(
        0.055,
        0.912,
        "Eleven years after the explosion, a bright arc still follows the earlier dust prediction. The single October frame cannot measure its motion.",
        fontsize=12,
        color=GRAY,
    )
    ds = {
        k: differ(im[k], im[{"red": "redpre", "uv": "uvpre"}.get(k, "before")])[0]
        for k in [*EARLY, "4073", "4275", "uv", "red"]
    }
    g = f.add_gridspec(
        1, 4, left=0.055, right=0.968, bottom=0.56, top=0.876, wspace=0.045
    )
    for i, (k, title, sub) in enumerate(
        [
            ("881", "A    July 2016", "4 frames"),
            ("1415", "December 2017", "2 frames"),
            ("4073", "March 2025", "4 frames"),
            ("4275", "October 2025", "1 frame  ·  coverage failed"),
        ]
    ):
        img = stamp(f.add_subplot(g[0, i]), ds[k], cc, t[k], title, sub)
    f.text(
        0.055,
        0.552,
        "Hubble F555W  −  2006 reference      N ↑   E ←      +  explosion site      Arc guides",
        size=10,
    )
    f.text(0.46, 0.552, "228 pc", color=B, weight="bold", size=10)
    f.text(0.512, 0.552, "330 pc", color=R, weight="bold", size=10)
    cb = f.colorbar(
        img,
        cax=f.add_axes([0.662, 0.551, 0.285, 0.012]),
        orientation="horizontal",
        ticks=[-3, 0, 1, 3, 6, 10],
    )
    cb.set_ticks([-3, 0, 1, 3, 6, 10], labels=["−3", "0", "1", "3", "6", "10"])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=8.5, length=2, pad=1)
    f.text(
        0.055,
        0.523,
        "Gold is excess light. Blue is a deficit. Same scale in all four frames, central 0.29″ masked.",
        color=GRAY,
        size=9.6,
    )
    ax = f.add_axes([0.085, 0.127, 0.338, 0.33])
    ax.set_title(
        "B    How far did the light reach?", loc="left", size=13, weight="bold", pad=11
    )
    dt = np.linspace(191, 4300, 201)
    for z, c, style, label in [
        (330, R, ":", "330 pc  ·  Crotts"),
        (228, B, "-", "228 ± 7 pc  ·  Yang et al."),
    ]:
        y = radius(z, dt)
        if z == 228:
            ax.fill_between(
                dt / 365.25, radius(221, dt), radius(235, dt), color=c, alpha=0.12
            )
        ax.plot(dt / 365.25, y, style, color=c, label=label, lw=1.9)
    for i, k in enumerate(EARLY):
        peak = estimate(ds[k], cc, t[k])[1]
        err = max(0.04, peak[1:, 0].std(ddof=1))
        ax.errorbar(
            t[k] / 365.25,
            peak[0, 0],
            yerr=err,
            fmt="o",
            ms=5.4,
            mfc=DARK if i else "white",
            mec=DARK,
            ecolor=DARK,
            capsize=2,
            lw=0.85,
            zorder=3,
        )
    k = "4073"
    q, _ = angular_test(ds[k], cc, radius(228, t[k]))
    ax.errorbar(
        t[k] / 365.25, q[0], yerr=0.071, fmt="o", ms=8, color=DARK, capsize=4, zorder=5
    )
    ax.annotate(
        "March 2025\n2.28″  ≈  39 pc",
        xy=(t[k] / 365.25, q[0]),
        xytext=(7.35, 1.28),
        arrowprops={"arrowstyle": "-", "color": GRAY},
        fontsize=11,
        weight="bold",
    )
    ax.set(
        xlim=(0, 12.35),
        ylim=(-0.13, 3.18),
        xlabel="Years since maximum light",
        ylabel="Radius of optical arc (arcsec)",
    )
    ax.legend(loc="upper left", frameon=False, fontsize=10)
    ax.grid(axis="y", color="#e1e6eb", lw=0.6)
    tidy(ax)
    g = f.add_gridspec(
        2, 2, left=0.488, right=0.967, bottom=0.127, top=0.457, wspace=0.20, hspace=0.72
    )
    ds["4275"] = differ(im["oct80"], im["before80"])[0]
    for idx, (k, label, score) in enumerate(
        [
            ("4073", "C    March 2025  ·  F555W", "0/360 as high"),
            ("4275", "D    October  ·  revised mask", "3/360 at 70%"),
            ("red", "E    June 2019  ·  F814W", "40/265"),
            ("uv", "F    October 2024  ·  F336W", "259/360"),
        ]
    ):
        field(
            f.add_subplot(g[idx // 2, idx % 2]),
            ds[k],
            cc,
            t[k],
            score,
            228 if idx < 2 else 220.13,
            label,
        )
    f.text(
        0.449,
        0.295,
        "Arc minus opposite side",
        rotation=90,
        ha="center",
        va="center",
        size=10,
    )
    f.text(
        0.055,
        0.050,
        "B   Open circle marks the early glare-affected visit. Band varies depth at fixed distance.   C–F   Teal window shows the forecast search. Rust marks the 330 pc prediction.",
        size=9.75,
    )
    f.text(
        0.055,
        0.028,
        "Grey spans the pointwise central 95% of displaced sites. Counts compare window maxima. Images and profiles in 10⁻¹⁸ erg s⁻¹ cm⁻² Å⁻¹ arcsec⁻².  NASA / ESA / STScI.",
        size=9.75,
        color=GRAY,
    )
    f.savefig("echo.png", dpi=190)


if __name__ == "__main__":
    main()
