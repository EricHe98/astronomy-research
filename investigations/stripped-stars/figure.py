"""Rebuild the deciding figure without catalogue or archive access."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from orbit import (
    ROOT,
    TARGET,
    load,
    select,
    model,
    errors,
    plate,
    clean,
    groups,
    fit,
    plane,
)
from physical import P, T, e, A, I, N, W, numbers, zero, budget
from audit import sample, variants
from velocity import prepare, measure, component

ink = "#162f43"
teal = "#007871"
copper = "#bc4e2a"
blue = "#365e9f"
grey = "#627585"
pale = "#dce6ec"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#a6b5bf",
        "axes.labelcolor": ink,
        "text.color": ink,
        "xtick.color": grey,
        "ytick.color": grey,
        "legend.frameon": False,
        "axes.axisbelow": True,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "axes.titlesize": 13,
        "axes.titlepad": 12,
        "legend.fontsize": 9.4,
        "axes.labelsize": 10.5,
    }
)


def draw():
    fig = plt.figure(figsize=(13, 10.4), facecolor="white")
    grid = fig.add_gridspec(
        2, 2, left=0.079, right=0.97, bottom=0.109, top=0.855, hspace=0.45, wspace=0.245
    )
    fig.text(
        0.055,
        0.949,
        "28 Cygni   /   When a star’s orbit looks like Earth’s",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.056,
        0.909,
        "The stripped star takes 359 days to circle its partner. Accounting for that motion raises their combined mass estimate.",
        fontsize=12.4,
        color=grey,
    )
    d = select(sample(), TARGET)
    a = fit(d)
    p = a["par"] + zero()
    ax = fig.add_subplot(grid[0, 0])
    ax.set_title("A   Infrared images fix the orbit’s direction")
    c = pd.read_csv(ROOT / "chara.csv").query("star==@TARGET")
    r = np.deg2rad(c.pa.values)
    z = c.rho.values[:, None] * np.c_[np.sin(r), np.cos(r)]
    t = np.linspace(T - 0.5, T - 0.5 + P, 401)
    xy = plane(t, P, T, e, A, I, N, W)
    ax.plot(*(A * xy).T, color=ink, lw=1.8, label="Resolved relative orbit")
    ax.plot(
        *(-a["axis"] * xy).T,
        color=copper,
        lw=2,
        label="Light center around mass center",
    )
    ax.scatter(0, 0, color=ink, s=24, marker="+", zorder=8)
    for b, marker, color in [("H", "o", teal), ("K", "D", blue)]:
        v = c.band.values == b
        ax.scatter(
            *z[v].T,
            s=38,
            marker=marker,
            facecolor="white",
            edgecolor=color,
            lw=1.8,
            zorder=5,
            label="CHARA " + b,
        )
    ax.set(
        xlim=(12.5, -12.5),
        ylim=(-7.7, 7.7),
        xlabel="East offset (milliarcseconds)",
        ylabel="North offset (milliarcseconds)",
    )
    ax.set_aspect("equal", adjustable="box")
    ax.axhline(0, color=pale, zorder=0)
    ax.axvline(0, color=pale, zorder=0)
    ax.legend(loc="upper left", fontsize=8.7, handlelength=1.6)
    ax.text(
        0.967,
        0.047,
        "Same scale, different origins",
        ha="right",
        transform=ax.transAxes,
        color=grey,
        fontsize=8.8,
    )
    ax = fig.add_subplot(grid[0, 1])
    ax.set_title("B   Did the early fit predict the last two years?")
    q = select(load("late"), TARGET)
    pred = pd.read_csv(ROOT / "forecast.csv").iloc[0].axis
    w = 1 / errors(q)
    X = plate(q) * w[:, None]
    u = clean(X, w * model(q)) / w * pred
    v = clean(X, w * q.al.values) / w
    g = groups(q)
    ax.axhline(0, color=grey, lw=1.2, ls=":", label="No orbit")
    for h in np.unique(g):
        k = g == h
        avg = lambda y: np.average(y[k], weights=w[k] ** 2)
        # Retain a common-mode error at least as large as a typical single transit.
        ax.errorbar(
            avg(u),
            avg(v),
            xerr=np.ptp(u[k]) / 2,
            yerr=max(np.median(1 / w[k]), np.std(v[k])),
            fmt="o",
            ms=5,
            capsize=2,
            mfc=ink,
            mec="white",
            ecolor="#97aebc",
            elinewidth=1.15,
        )
    xx = np.array([-0.25, 0.25])
    ax.plot(xx, xx, color=teal, lw=2.5, label="Early forecast")
    ax.plot(xx, -xx, color=copper, lw=1.8, ls="--", label="Reversed")
    ax.set(
        xlim=(-0.265, 0.265),
        ylim=(-0.79, 0.95),
        xlabel="Predicted orbital shift after removing sky motion (mas)",
        ylabel="Measured shift after same projection (mas)",
    )
    ax.legend(loc="upper left", ncol=3, fontsize=8.7, columnspacing=1.4)
    ax.text(
        0.04,
        0.05,
        f"{len(q)} transits  /  {len(np.unique(g))} groups",
        transform=ax.transAxes,
        color=grey,
        fontsize=9.5,
    )
    ax = fig.add_subplot(grid[1, 0])
    ax.set_title("C   Ground spectra follow the 359-day orbit")
    vel = prepare(pd.read_csv(ROOT / "rv.csv"), "wings", "ccd", True)
    k = measure(vel, True)["k"]
    x, _, _, res, _ = measure(vel, True, details=True)
    phase = ((vel.hjd.to_numpy() - T) / P) % 1
    y = res + x * k
    ax.axhline(0, color=grey, lw=1.2, ls=":")
    ax.scatter(phase, y, s=13, color="#8199a9", alpha=0.53, lw=0)
    ax.axvspan(
        phase[(phase < 0.25)].max(), phase[(phase > 0.25)].min(), color=pale, alpha=0.5
    )
    xx = np.linspace(0, 1, 400)
    g = groups(d)
    for light, color, lsval in [(0.01, teal, "-"), (0.04, copper, "--")]:
        K = numbers(p, a["axis"], light)[8]
        from physical import jack

        deleted = [fit(d.loc[g != j]) for j in np.unique(g)]
        amp = jack(
            np.array([numbers(u["par"] + zero(), u["axis"], light)[8] for u in deleted])
        )
        v = -K * np.sin(2 * np.pi * xx)
        ax.fill_between(
            xx,
            v - amp * abs(np.sin(2 * np.pi * xx)),
            v + amp * abs(np.sin(2 * np.pi * xx)),
            color=color,
            alpha=0.08,
        )
        ax.plot(
            xx,
            v,
            color=color,
            ls=lsval,
            lw=2,
            label=f"{light:.0%} optical light  /  {K:.1f} km/s",
        )
    ax.text(
        0.25,
        0.49,
        "gap",
        rotation=90,
        transform=ax.transAxes,
        color=grey,
        va="center",
        ha="center",
    )
    ax.set(
        xlim=(0, 1),
        ylim=(-13.4, 15.2),
        xlabel="Orbit fraction from conjunction",
        ylabel="Hα velocity after instrument offsets (km/s)",
    )
    ax.legend(loc="upper left", ncol=2, fontsize=8.6, columnspacing=1.0)
    ax = fig.add_subplot(grid[1, 1])
    ax.set_title("D   More distance means more mass")
    # Illustrate the same nonlinear map in each case. Center-only span across
    # plate choices is separate from the uncertainty of one specific fit.
    pp = np.linspace(3.48, 4.54, 300)
    ax.plot(pp, numbers(pp, 0, 0)[3], color=ink, lw=1.5)
    grid = variants()
    from detector import stressful

    other = np.r_[grid.par.values, stressful().par.values] + zero()
    ax.axvspan(other.min(), other.max(), color=teal, alpha=0.095)
    h = budget(d, zero())
    no = a["par0"] + zero()
    z = groups(d)
    del_no = np.array([fit(d.loc[z != u])["par0"] for u in np.unique(z)])
    en = np.std(del_no) * np.sqrt(len(del_no) - 1)
    for par, sig, color, label in [
        (p, h[1, 1], teal, "With orbit"),
        (no, en, copper, "No orbit"),
    ]:
        mt = numbers(par, 0, 0)[3]
        ax.errorbar(
            par,
            mt,
            xerr=sig,
            fmt="o",
            color=color,
            mec="white",
            mew=0.9,
            capsize=4,
            ms=10,
            lw=2,
            zorder=4,
        )
        ax.text(
            par + 0.014,
            mt + 0.51,
            f"{label}   {mt:.1f}",
            color=color,
            weight="bold",
            fontsize=10,
        )
    ax.text(
        0.965,
        0.93,
        "Same Gaia visits\nSame CHARA orbit size",
        transform=ax.transAxes,
        color=grey,
        ha="right",
        va="top",
        fontsize=9.5,
    )
    ax.text(
        0.034,
        0.058,
        "Shading spans alternative fits",
        transform=ax.transAxes,
        color=teal,
        fontsize=9.5,
    )
    ax.set(
        xlim=(3.48, 4.54),
        ylim=(4.0, 10.45),
        xlabel="Parallax with the same zero-point correction (mas)",
        ylabel="Total mass (Suns)",
    )
    for ax in fig.axes:
        ax.tick_params(length=3, pad=5)
        ax.grid(axis="y", alpha=0.5, color=pale, linewidth=0.7)
    fig.text(
        0.055,
        0.038,
        "A and B use the orbit of Klement et al. (2024). C tests two light fractions with Harmanec et al. (2025) data. Gaia alone cannot split the masses.",
        color=grey,
        fontsize=9.7,
    )
    fig.savefig(ROOT / "orbit.png", dpi=178)
    plt.close(fig)


if __name__ == "__main__":
    draw()
