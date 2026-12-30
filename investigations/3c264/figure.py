"""Recreate the evidence figure from stored pixels and field controls."""

import contextlib, io
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from verify import ROOT, read, stats, intensity, exposures, polarization, grid, cut, net
import numpy as np

INK = "#112941"
GRAY = "#516479"
BLUE = "#1269a0"
JADE = "#00806b"
RED = "#b24622"
LIGHT = "#dce4eb"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": LIGHT,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "axes.facecolor": "white",
        "axes.titlelocation": "left",
    }
)


def title(ax, label, txt):
    ax.text(
        0,
        1.15,
        label + "   " + txt,
        transform=ax.transAxes,
        weight="bold",
        fontsize=12.5,
    )


def note(ax, txt):
    ax.text(0, 1.055, txt, transform=ax.transAxes, fontsize=9.25, color=GRAY)


def main():
    a, data, raw, d = read()
    with contextlib.redirect_stdout(io.StringIO()):
        m = stats(a, data, d)
        q = intensity(a, d, m, exposures(raw))
        prof, hom, forward, late, pp = polarization(a, data, d)
    fig = plt.figure(figsize=(13.0, 10.2))
    fig.text(
        0.065,
        0.947,
        "3C 264    /    Did the jet flare as two bright patches converged?",
        weight="bold",
        fontsize=19,
    )
    fig.text(
        0.065,
        0.908,
        "The blended light stayed near its earlier level. Different image blur can mimic part of the change in polarization.",
        fontsize=12,
        color=GRAY,
    )
    gs = fig.add_gridspec(
        2,
        2,
        left=0.07,
        right=0.964,
        top=0.816,
        bottom=0.106,
        wspace=0.29,
        hspace=0.61,
        width_ratios=[1.07, 1],
    )
    base = fig.add_subplot(gs[0, 0])
    base.axis("off")
    title(base, "A", "The jet, looking out from the nucleus")
    note(base, "Same scale and stretch in blue. Webb shows a redder band.")
    sub = gs[0, 0].subgridspec(3, 1, hspace=0.035)
    x = grid((0.128, 0.812), 0.002)
    y = grid((-0.10, 0.10), 0.002)
    cmap = LinearSegmentedColormap.from_list(
        "jetlight", ["#091730", "#294775", "#4782a8", "#62c7c5", "#ffda8a", "#fff5c2"]
    )
    for i, (k, txt) in enumerate(
        [
            ("19b", "2019  Hubble  ·  477 nm"),
            ("25r", "2025  Webb  ·  700 nm"),
            ("26b", "2026  Hubble  ·  477 nm"),
        ]
    ):
        a1 = fig.add_subplot(sub[i])
        z = cut(d[k], x, y)
        a1.imshow(
            z,
            origin="lower",
            extent=[x.min() * 1000, x.max() * 1000, -100, 100],
            vmin=0,
            vmax=1350 if k == "25r" else 850,
            cmap=cmap,
            aspect="auto",
        )
        a1.set_yticks([])
        for r in [257.5, 582.5]:
            a1.axvline(r, lw=0.95, color="white", ls=(0, (2, 2)), alpha=0.93)
        a1.text(
            0.98,
            0.79,
            txt,
            transform=a1.transAxes,
            ha="right",
            color="white",
            fontsize=8.6,
            weight="bold",
            bbox=dict(facecolor="#091730", alpha=0.79, edgecolor="none", pad=2),
        )
        a1.set_xticks(range(200, 801, 100) if i == 2 else [])
        if i == 2:
            a1.set_xlabel(
                "Distance along jet (mas)   ·   dashed lines mark aperture span"
            )
    b = fig.add_subplot(gs[0, 1])
    title(b, "B", "No large rise in the combined light")
    note(b, "2026 / earlier flux   ·   bars show ±3 error scales")
    b.axvline(1, ymax=0.86, color=INK, lw=1.2, ls="--")
    for row, band in enumerate("ubiv"):
        pos = 3 - row
        ratio, largest, floor, limit = q[band]
        b.errorbar(
            largest,
            pos,
            xerr=3 * floor,
            fmt="o",
            ms=7,
            mfc=BLUE,
            mec="white",
            color=BLUE,
            capsize=4,
            lw=2,
            label="High-side ratio" if row == 0 else None,
        )
        b.plot(
            ratio,
            pos,
            "o",
            mfc="none",
            mec=INK,
            ms=8,
            mew=1.2,
            label="Direct ratio" if row == 0 else None,
        )
        if band in "bv":
            f = m["19b" if band == "b" else "14v"][0][0]
            incr = (
                10.8
                * ((477.26 / 592.19) ** 1.1 if band == "b" else 1)
                * (0.821 if band == "b" else 0.813)
                / f
            )
            b.plot(
                1 + incr,
                pos,
                marker="D",
                ms=7,
                color=RED,
                label="+2014 knot flux" if band == "b" else None,
            )
    b.set_yticks(
        range(4),
        ["592 nm\nvs 2014", "803 nm\nvs 2019", "477 nm\nvs 2019", "237 nm\nvs 2019"],
        fontsize=9,
    )
    b.set_xlim(0.44, 1.51)
    b.set_ylim(-0.55, 4.05)
    b.grid(axis="x", color=LIGHT, lw=0.6)
    b.set_xlabel("Flux ratio   ·   1 means unchanged")
    b.legend(
        loc="upper center",
        bbox_to_anchor=(0.50, 1.014),
        frameon=False,
        fontsize=8.4,
        ncol=3,
        handletextpad=0.12,
        columnspacing=0.72,
    )
    c = fig.add_subplot(gs[1, 0])
    title(c, "C", "Less polarized light beyond the center?")
    note(c, "Overlapping 90 mas apertures   ·   before matching image blur")
    c.axvspan(515, 525, color=LIGHT)
    xx = np.arange(320, 681, 20)
    for p, col, lab, style in zip(
        prof,
        [GRAY, JADE, BLUE, RED],
        ["2002 HRC", "2016 WFC", "2018 WFC", "2026 WFC"],
        [":", "--", "-", "-"],
    ):
        c.plot(xx, abs(p) * 100, color=col, ls=style, lw=2.2, label=lab)
        c.scatter(
            [520], [abs(p[10]) * 100], s=42, edgecolors="white", color=col, zorder=5
        )
    c.set(
        ylabel="Linear polarization (%)",
        xlabel="Distance along jet (mas)",
        ylim=(0, 29),
        xlim=(320, 680),
    )
    c.grid(axis="y", lw=0.6, color=LIGHT)
    c.legend(
        loc="upper center",
        frameon=False,
        fontsize=8.8,
        ncol=4,
        handlelength=1.6,
        columnspacing=1.0,
    )
    e = fig.add_subplot(gs[1, 1])
    title(e, "D", "How much can the camera explain?")
    note(e, "At 520 mas   ·   same sky passed through the 2026 optics")
    for j in range(2):
        y0 = 1 - j
        vals = 100 * forward[j]
        e.plot([min(vals), max(vals)], [y0, y0], color=GRAY, lw=1.15)
        e.scatter(
            vals,
            [y0, y0],
            s=60,
            marker="D",
            color=GRAY,
            label="Unchanged sky, two blur estimates" if j == 0 else None,
        )
        e.scatter(
            [100 * late],
            [y0],
            color=RED,
            s=95,
            edgecolor="white",
            label="2026, same smoothing" if j == 0 else None,
        )
    e.set_yticks([1, 0], ["From 2016", "From 2018"], fontsize=9)
    e.set(
        xlim=(0, 24),
        ylim=(-0.92, 1.66),
        xlabel="Apparent polarization at 2026 resolution (%)",
    )
    e.grid(axis="x", color=LIGHT, lw=0.6)
    e.legend(loc="lower left", frameon=False, fontsize=9.1)
    e.text(
        0.045,
        0.88,
        "One late visit. The residual is suggestive.",
        transform=e.transAxes,
        weight="bold",
        color=RED,
        fontsize=9.6,
    )
    fig.text(
        0.07,
        0.024,
        "HST / ACS, WFC3 and JWST / NIRCam   ·   1 mas ≈ 0.44 pc projected. Polarization tests are retrospective. The shock model assumes unchanged underlying jet light.",
        color=GRAY,
        fontsize=9,
    )
    fig.savefig(ROOT / "jet.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    main()
