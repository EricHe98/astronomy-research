"""Single deciding figure from the reduced data."""

import matplotlib

matplotlib.use("Agg")
import numpy as np
from images import register
from matplotlib import pyplot as plt
from matplotlib.ticker import MultipleLocator
from measure import (
    astro,
    banddata,
    coeff,
    cycle,
    line_check,
    matched,
    report,
    stress,
    target,
)
from tracers import VV
from uves import bynight

INK = "#162b40"
SLATE = "#465f75"
GREEN = "#007663"
AMBER = "#bd4b20"
BLUE = "#255cad"
GRAY = "#838b94"


def draw(a, path):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.labelcolor": INK,
            "text.color": INK,
            "xtick.color": SLATE,
            "ytick.color": SLATE,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.spines.left": False,
            "axes.edgecolor": "#c7d2d8",
            "axes.titleweight": "bold",
            "axes.titlesize": 13,
            "axes.titlepad": 10,
            "legend.frameon": False,
            "legend.fontsize": 9,
        }
    )
    fig = plt.figure(figsize=(13.3, 12.8), facecolor="white")
    gs = fig.add_gridspec(
        3,
        2,
        left=0.076,
        right=0.966,
        bottom=0.069,
        top=0.882,
        wspace=0.225,
        hspace=0.48,
        height_ratios=[0.91, 1.1, 1.02],
    )
    axes = [fig.add_subplot(i) for i in gs]
    for ax in axes:
        ax.grid(axis="y", color="#e3ebee", lw=0.7)
        ax.set_axisbelow(True)
        ax.tick_params(length=2.5)
    fig.text(
        0.046, 0.955, "RS Ophiuchi   /   Which lines follow the red giant?", size=23, weight="bold"
    )
    fig.text(
        0.047,
        0.922,
        "The deep trough near magnesium barely shifts. Red lines move with the giant. A second set of telescopes sees the difference.",
        size=12,
        color=SLATE,
    )
    ledger, uv, ga, red, core, t, o = target(a)
    subset = [r for r in ledger if not r[4]]
    theta = cycle(red[:, 0])
    s = np.sin(theta * 2 * np.pi)
    for ax, j, title in zip(
        axes[:2], [2, 4], ["A    Near Mg I 5183.6 Å", "B    Near Ca I 6439.1 Å"]
    ):
        ax.set_title(title, loc="left")
        y = np.stack([bynight(subset, v)[:, 1] for v in a["cores"][:, j].T], axis=1)
        for m, c, name in [(s < -0.65, BLUE, "Approaching"), (s > 0.65, AMBER, "Receding")]:
            lo, mid, hi = np.percentile(y[m], [16, 50, 84], axis=0)
            ax.plot(VV, mid, color=c, label=f"{name} · {sum(m)} nights", lw=2)
            ax.fill_between(VV, lo, hi, color=c, alpha=0.12, linewidth=0)
        ax.set(
            xlim=(-114, 36),
            ylim=(0.31, 1.34),
            xlabel="Velocity relative to the laboratory line (km/s)",
            ylabel="Flux / local sidebands",
        )
        ax.legend(
            loc="lower right", ncols=2, handlelength=1.5, columnspacing=1.0, borderaxespad=0.3
        )
        ax.text(
            0.025,
            0.91,
            "UVES  ·  median and 16–84% spread",
            transform=ax.transAxes,
            size=9,
            color=SLATE,
        )
    u, v = axes[2:4]
    ph = np.linspace(0, 1, 401)
    wave = np.sin(2 * np.pi * ph)
    m = matched(red, core)
    u.set_title("C    Same nights, different motions", loc="left")
    for j, c, name, sym in [(0, GREEN, "Red windows", "o"), (1, AMBER, "5183.6 Å trough", "^")]:
        k, d, z, _, _ = coeff(np.c_[red[:, 0], m[:, j]])
        u.scatter(
            theta,
            m[:, j] - z,
            s=28,
            marker=sym,
            color=c,
            edgecolor="white",
            linewidth=0.55,
            zorder=3,
            label=name,
        )
        u.plot(ph, k * np.sin(2 * np.pi * (ph - d)), color=c, lw=2)
    u.plot(ph, 17.5 * wave, color=SLATE, lw=1.15, ls="--", label="2009 orbit")
    u.legend(loc="upper center", ncols=3, columnspacing=0.8, handlelength=1.65)
    u.set(ylabel="Velocity around fitted mean (km/s)", ylim=(-32, 35))
    v.set_title("D    Independent test · 42 ARAS spectra", loc="left")
    y = a["ARAS"][:, 3]
    k = stress(t, o, y)[0]
    se = line_check(a)[2]
    s0 = np.sin(2 * np.pi * cycle(t))
    for i, c, mk in zip(np.unique(o), [AMBER, INK, BLUE, GREEN], ["D", "x", "o", "^"]):
        r = o == i
        v.scatter(
            cycle(t[r]),
            y[r] - np.mean((y - k * s0)[r]),
            s=27,
            marker=mk,
            color=c,
            alpha=0.83,
            label=i,
            zorder=3,
        )
    v.axhline(0, color=GRAY, ls=":", lw=1.5)
    v.plot(ph, wave * report(np.c_[red[:, 0], m[:, 3]])[5], color=SLATE, lw=1.4, ls="--")
    v.plot(ph, wave * k, color=BLUE, lw=2)
    v.fill_between(ph, (k - se) * wave, (k + se) * wave, color=BLUE, alpha=0.12)
    v.set(ylabel="Red minus 5183.6 Å (km/s)", ylim=(-49, 39))
    v.legend(loc="lower center", ncols=4, columnspacing=0.8, handletextpad=0.3)
    v.text(
        0.04,
        0.91,
        "Solid · ARAS ±1 error     Dashed · VLT     Dotted · no difference",
        transform=v.transAxes,
        size=9,
    )
    for ax in [u, v]:
        ax.set(xlabel="Orbital phase  ·  453.6 days", xlim=(-0.01, 1.01))
        ax.xaxis.set_major_locator(MultipleLocator(0.2))
    e, h = axes[4:]
    e.set_title("E    The wavelength window changes the answer", loc="left", size=12.5)
    b, _, mg = banddata(a, ledger)
    e.axvline(17.5, color=SLATE, ls="--", lw=1.3)
    for i, (d, label, c) in enumerate(
        [
            (red, "Red · all", GREEN),
            (mg[1, 0], "5200 · masked", GREEN),
            (b[3, 0], "5200 · original width", AMBER),
            (mg[0, 0], "5190 · masked", GREEN),
            (b[0, 0], "5190 · original width", AMBER),
            (a["DK94"], "1994 data refit", SLATE),
        ]
    ):
        z = report(d)
        e.errorbar(z[1], i, xerr=max(z[6], z[9]), fmt="o", color=c, capsize=3, ms=6)
        e.text(3.8, i, label, va="center", size=9.5)
    e.set(
        xticks=range(10, 24, 2),
        xlim=(3.5, 23.25),
        ylim=(-1.15, 5.55),
        yticks=[],
        xlabel="Fitted semi-amplitude (km/s)",
    )
    e.text(17.5, 5.13, " 2009 combined", size=9, color=SLATE)
    e.text(3.8, -0.8, "Masked · excludes all three Mg b regions", size=9, color=SLATE)
    h.set_title("F    The 2006 blast and the orbit’s pole", loc="left")
    e0, n, f = register(a["stamps"], a["cd"])
    img = f[:2].mean(0)
    h.grid(False)
    h.imshow(
        np.arcsinh(img / 0.00003),
        origin="lower",
        extent=(-0.405, 0.405, -0.405, 0.405),
        cmap="magma",
        vmin=0,
        vmax=5.6,
        interpolation="nearest",
    )
    for pa, c, ls in [((astro(a)[2][0][-1] + 90) % 180, "#61ecdf", "-"), (85, "white", "--")]:
        for sign in [-1, 1]:
            r = np.array([0.10, 0.33]) * sign
            h.plot(r * np.sin(np.deg2rad(pa)), r * np.cos(np.deg2rad(pa)), color=c, ls=ls, lw=1.5)
    h.set(
        xlim=(0.38, -0.38),
        ylim=(-0.3, 0.3),
        xticks=[0.3, 0, -0.3],
        yticks=[-0.2, 0, 0.2],
        xlabel="East offset (arcsec)",
        ylabel="North (arcsec)",
    )
    h.text(0.04, 0.91, "Hubble · [O III] · day 155", color="white", transform=h.transAxes, size=9)
    h.text(0.04, 0.15, "Solid · projected pole", color="#61ecdf", transform=h.transAxes, size=9)
    h.text(
        0.04, 0.055, "Dashed · published flow axis", color="white", transform=h.transAxes, size=9
    )
    fig.text(
        0.046,
        0.013,
        "Each symbol in C and D is one night or exposure. D fits an offset per observer. E shows the larger night or season jackknife error. F shows the registered field.",
        color=SLATE,
        size=9,
    )
    fig.savefig(path, dpi=160, facecolor="white")
    plt.close(fig)
