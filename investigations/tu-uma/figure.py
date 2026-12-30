"""Deciding evidence from derived visits, scan positions and pulse timings."""

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from sky import ROOT, YEAR
from motion import Orbit, L2, apparent, companion
from forecast import fit_at, hip_test
from rivals import read_inputs, unrestricted, free_mass
from history import historical, baseline, refit, predict
from pulse import compare, delays

INK = "#132C45"
OCEAN = "#007C83"
RUST = "#B64620"
MAUVE = "#785598"
GRAY = "#516578"
LIGHT = "#DCE4EB"
mpl.rcParams.update(
    {
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#98A9B6",
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "axes.labelpad": 6,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "axes.axisbelow": True,
    }
)


def header(ax, tag, title, desc):
    ax.text(
        0,
        1.145,
        tag + "   " + title,
        weight="bold",
        fontsize=13,
        transform=ax.transAxes,
    )
    ax.text(0, 1.052, desc, fontsize=9.2, color=GRAY, transform=ax.transAxes)
    ax.grid(color=LIGHT, lw=0.65)


def orbit(ax, g):
    header(
        ax,
        "A",
        "What Gaia alone would imply",
        "Apparent orbit of the pulsating star about the mass center",
    )
    for k, color, title in [(1.98, RUST, "1.98 Suns"), (None, OCEAN, "Free mass")]:
        result = fit_at(g, k)
        _, i, n, b, _ = result

        def track(t):
            return b[4] * apparent(t, L2, i, n)

        t = np.linspace(L2[2], L2[2] + L2[0], 1000)
        x, y = track(t).T
        ax.plot(x, y, color=color, lw=1.35, ls="--" if k else "-", label=title)
        ax.plot(*track(g.d.mjd.values).T, color=color, lw=4, solid_capstyle="round")
    ax.scatter(0, 0, marker="+", s=90, color=INK, zorder=4)
    ax.set(
        xlabel="East (mas)", ylabel="North (mas)", xlim=(-12, 21), ylim=(-13.5, 13.5)
    )
    ax.set_aspect("equal", adjustable="box")
    ax.legend(loc="upper left")
    ax.text(
        0.03,
        0.035,
        "Thick segments cover the Gaia years",
        transform=ax.transAxes,
        color=GRAY,
        fontsize=9,
    )


def earlier(ax, d, u):
    header(
        ax,
        "B",
        "Where was the star in 1991?",
        "Offset from straight Gaia motion at the Hipparcos scans",
    )
    obs, se, h = hip_test(d, u, 2.9132)
    ax.axhline(0, color=GRAY, lw=0.65)
    ax.axvline(0, color=GRAY, lw=0.65)
    ax.scatter(0, 0, color=GRAY, s=36, marker="x")
    for j, c in [(10, RUST), (11, RUST), (0, OCEAN)]:
        v = h.iloc[j]
        err = np.sqrt(v[["se", "sn"]].to_numpy(float) ** 2 + 2.9132**2 - se[:2] ** 2)
        ax.errorbar(
            v.east,
            v.north,
            xerr=err[0],
            yerr=err[1],
            marker="s" if j else "o",
            ms=6,
            color=c,
            capsize=3,
            lw=1.4,
        )
    ax.errorbar(
        *obs[:2],
        xerr=se[0],
        yerr=se[1],
        marker="D",
        ms=6.2,
        color=INK,
        lw=1.7,
        capsize=3,
    )
    for j, label, xy, txt, c in [
        (0, "Free mass", h.iloc[0][["east", "north"]], (24, -13), OCEAN),
        (1, "Hipparcos", obs[:2], (-2, 17), INK),
        (10, "1.98 Suns", h.iloc[10][["east", "north"]], (27, -37), RUST),
        (11, "1.98 Suns", h.iloc[11][["east", "north"]], (19, 34), RUST),
    ]:
        ax.annotate(
            label,
            xy=tuple(xy),
            xytext=txt,
            fontsize=9.5,
            color=c,
            weight="bold",
            arrowprops={"arrowstyle": "-", "color": c, "lw": 0.7},
        )
    ax.set(
        xlabel="East offset (mas)",
        ylabel="North offset (mas)",
        xlim=(-15, 56),
        ylim=(-56, 46),
    )
    ax.text(
        0.04,
        0.045,
        "Both directions shown for 1.98 Suns",
        transform=ax.transAxes,
        fontsize=8.8,
        color=GRAY,
    )


def profile(ax, m):
    header(
        ax,
        "C",
        "Does a heavy object fit?",
        "Dark companion, fixed 23.27-year period and orbital phase",
    )
    v = unrestricted(m.d, m.u)[0]
    x = np.r_[np.linspace(0.2, 0.6, 9), np.arange(0.7, 2.31, 0.1), 1.98]
    x = np.sort(x)
    y = np.array([free_mass(m, z)[0] - v for z in x])
    grid = np.r_[companion(np.pi / 2), np.linspace(0.36, 2.3, 82)]
    c = m.fit()[0]
    cost = np.array([fit_at(m, z)[0] - c for z in grid])
    ax.axvspan(1.65, 2.31, color="#F8E6DE")
    ax.plot(grid, cost, color=OCEAN, lw=2.4, label="Timing orbit fixed")
    ax.plot(x, y, ls="--", color=MAUVE, lw=2, label="Delay size and angle free")
    ax.axhline(9, color=GRAY, lw=1, ls=":")
    ax.text(2.29, 11, "9", ha="right", color=GRAY, fontsize=9)
    ax.text(1.98, 151, "2019 mass range", ha="center", fontsize=9, color=RUST)
    ax.scatter(
        [1.98, 1.98],
        [fit_at(m, 1.98)[0] - c, free_mass(m, 1.98)[0] - v],
        color=[OCEAN, MAUVE],
        s=32,
        zorder=4,
    )
    ax.legend(loc="upper left", handlelength=2)
    ax.set(
        xlabel="Companion mass (Suns)",
        ylabel="Extra fit cost  Δχ²",
        xlim=(0.17, 2.34),
        ylim=(-4, 164),
    )


def chronology(ax, h):
    header(
        ax,
        "D",
        "The pulse timings trace cycles and a slow drift",
        "Observed minus calculated arrival after removing the quadratic pulsation clock",
    )
    for name, mask, c in [
        ("Photographic", h.method == "pg", GRAY),
        ("Electronic", h.method != "pg", OCEAN),
    ]:
        g = h.loc[mask]
        x = 2000 + (baseline(g.cycle.values) - 51544.5) / YEAR
        err = g.method.map(
            {"ccd": 0.0017, "dslr": 0.0017, "pe": 0.0024, "pg": 0.0066}
        ).to_numpy()
        ax.errorbar(
            x,
            g.oc_seconds / 60,
            yerr=err * 1440,
            fmt="o",
            color=c,
            ms=3.3,
            alpha=0.67,
            elinewidth=0.7,
            label=name,
        )
    times = np.linspace(baseline(h.cycle.min()), baseline(h.cycle.max()), 1750)
    ax.plot(
        2000 + (times - 51544.5) / YEAR,
        1440 * delays(times),
        lw=1.5,
        color=INK,
        label="Liška model 2",
    )
    full, _, _ = refit(h)
    k = np.linspace(h.cycle.min(), h.cycle.max(), 1750)
    ax.plot(
        2000 + (baseline(k) - 51544.5) / YEAR,
        predict(k, full) / 60,
        lw=1.35,
        color=RUST,
        ls="--",
        label="All 253 refit",
    )
    ax.set(
        xlabel="Year of maximum light",
        ylabel="Timing residual (min)",
        xlim=(1897, 2017),
        ylim=(-56, 56),
    )
    ax.legend(loc="upper center", ncol=4)


def check(ax, h):
    header(ax, "E", "TESS pulses arrived early", "Extra delay from 2020 to 2022")
    p = pd.read_csv(ROOT / "pulses.csv.gz")
    z, err = compare(p)[:2]
    for j, x in enumerate([h, h[h.method != "pg"]]):
        _, _, e, _, pred = historical(x)
        ax.errorbar(pred, j + 1, xerr=e[-1], color=RUST, capsize=4, marker="o", lw=1.8)
        ax.text(
            pred,
            j + 1 + 0.21,
            f"{pred:.0f} ± {e[-1]:.0f} s",
            color=RUST,
            ha="center",
            fontsize=9.4,
        )
    ax.errorbar(z, 0, xerr=err, color=INK, capsize=4, marker="D", lw=1.8)
    ax.text(z, 0 + 0.21, f"{z:.0f} ± {err:.1f} s", color=INK, ha="center", fontsize=9.4)
    ax.set(
        xlabel="Delay change (seconds)",
        yticks=[0, 1, 2],
        yticklabels=["TESS", "All 253", "Elec. 220"],
        ylim=(-0.46, 2.68),
        xlim=(147, 416),
    )


def main():
    d, u = read_inputs()
    h = pd.read_csv(ROOT / "maxima.csv")
    fig = plt.figure(figsize=(15, 9), facecolor="white")
    fig.text(
        0.055,
        0.952,
        "TU Ursae Majoris   /   The small sky motion disfavors a heavy dark companion",
        fontsize=20,
        weight="bold",
    )
    fig.text(
        0.056,
        0.912,
        "The historical orbit predicts the early position more closely with a light companion. Its precise timing forecast fails, so the mass remains conditional.",
        fontsize=11.6,
        color=GRAY,
    )
    grid = fig.add_gridspec(
        2, 3, left=0.062, right=0.978, bottom=0.135, top=0.815, wspace=0.33, hspace=0.63
    )
    orbit(fig.add_subplot(grid[0, 0]), Orbit(d))
    earlier(fig.add_subplot(grid[0, 1]), d, u)
    profile(fig.add_subplot(grid[0, 2]), Orbit(d, u))
    chronology(fig.add_subplot(grid[1, :2]), h)
    check(fig.add_subplot(grid[1, 2]), h)
    fig.text(
        0.056,
        0.031,
        "mas = milliarcseconds.   B shows forecast and observation error scales separately.   C assumes a 0.60-solar-mass primary.   E uses block errors.",
        fontsize=9.5,
        color=GRAY,
    )
    fig.savefig(ROOT / "orbit.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
