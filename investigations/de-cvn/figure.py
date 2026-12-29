"""One view of what changes when the same body must explain both observables."""

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import numpy as np
from verify import read
from joint import Clock, ROOT, times, search_pair
from tests_sky import profile_sky
from sky import K, PHI, YR, T0, LIGHT, YEARS

ink = "#182f44"
blue = "#196595"
red = "#b84724"
teal = "#007465"
muted = "#516679"
gold = "#efad63"
mpl.rcParams.update(
    {
        "font.size": 11,
        "axes.labelcolor": ink,
        "text.color": ink,
        "axes.titlecolor": ink,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#acbac6",
        "axes.axisbelow": True,
        "axes.titleweight": 600,
        "legend.frameon": False,
    }
)


def title(ax, letter, text):
    ax.text(
        0, 1.069, letter, weight="bold", size=12, transform=ax.transAxes, color=teal
    )
    ax.text(0.055, 1.069, text, weight="bold", size=13, transform=ax.transAxes)


def schematic(ax, s):
    title(ax, "A", "One orbit would give two signals")
    ax.axis("off")
    z = ax.inset_axes([-0.017, 0.025, 0.51, 0.98])
    z.set_aspect("equal")
    z.set_xlim(-1.36, 1.36)
    z.set_ylim(-1.44, 1.36)
    z.axis("off")
    z.add_patch(Circle((0, 0), 1, ec="#a8b9c7", fc="#f4f8fa", lw=1.4))
    u = 2 * np.pi * (s.d.time.to_numpy() - T0) / (YEARS * YR) + np.radians(PHI)
    t = np.linspace(u.min(), u.max(), 256)
    z.plot(np.cos(t), np.sin(t), lw=4, color=blue)
    z.scatter(np.cos(u), np.sin(u), s=8, color=ink, zorder=4)
    z.plot(0, 0, "+", color=ink, ms=10)
    z.annotate(
        "", xy=(1, 0), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=teal, lw=2)
    )
    z.annotate(
        "", xy=(0, 1), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=red, lw=2)
    )
    z.text(0.49, -0.2, "Sky", ha="center", color=teal, weight="bold")
    z.text(-0.085, 0.53, "Delay", va="center", ha="right", color=red, weight="bold")
    z.annotate(
        "To Earth",
        xy=(0, -1.39),
        xytext=(0, -0.63),
        ha="center",
        va="center",
        arrowprops=dict(arrowstyle="->", color=muted),
        size=10,
    )
    z.add_patch(
        Circle((-0.12, 1), 0.133, facecolor=gold, edgecolor="#ad642b", zorder=6)
    )
    z.add_patch(
        Circle((0.09, 1), 0.055, facecolor="#eefaff", edgecolor=ink, lw=1.25, zorder=6)
    )
    ax.text(
        0.525,
        0.965,
        "Proposed 11.22-year circle",
        transform=ax.transAxes,
        weight="bold",
        va="top",
    )
    ax.text(
        0.525,
        0.84,
        "The planet would pull both stars\naround a shared center.",
        transform=ax.transAxes,
        va="top",
        linespacing=1.4,
    )
    ax.text(
        0.525,
        0.60,
        f"{K:.1f} light-seconds",
        color=red,
        weight="bold",
        size=13,
        transform=ax.transAxes,
    )
    ax.text(0.525, 0.513, "along our line of sight", transform=ax.transAxes)
    ax.text(
        0.525,
        0.34,
        f"At least {s.plx*K/LIGHT:.2f} mas",
        color=teal,
        weight="bold",
        size=13,
        transform=ax.transAxes,
    )
    ax.text(0.525, 0.253, "sideways on the sky", transform=ax.transAxes)
    ax.text(
        0.525,
        0.077,
        "Blue arc = Gaia coverage",
        color=blue,
        weight="bold",
        transform=ax.transAxes,
        size=10,
    )
    ax.text(
        0,
        -0.19,
        "Edge-on example viewed from above the orbital plane. Stars enlarged.",
        size=9.6,
        color=muted,
        transform=ax.transAxes,
    )


def timing(ax, d, f):
    title(ax, "B", "A timing wave predicts later eclipses")
    v = f[f.dt == 120]
    c = Clock(d[d.cycle <= 13999], 2)
    t = d[d.cycle > 13999]
    n = np.linspace(16000, 21290, 240)
    year = lambda n: times(n) + 2017.5
    for m, col, label in [
        (0, muted, "Quadratic only"),
        (1, teal, "Quadratic + fixed wave"),
    ]:
        y, err, *_ = c.simple(n, m)
        ax.plot(
            year(n),
            y,
            color=col,
            ls="--" if not m else "-",
            lw=2,
            label=label,
            zorder=3,
        )
        ax.fill_between(year(n), y - err, y + err, color=col, alpha=0.115, lw=0)
    ax.errorbar(
        year(t.cycle),
        t.oc,
        yerr=np.hypot(t.err, 3),
        fmt="o",
        ms=4,
        color=ink,
        alpha=0.75,
        label="Ground",
        capsize=2,
    )
    ax.errorbar(
        year(v.cycle),
        v.center,
        yerr=v.error,
        fmt="D",
        ms=6,
        color=red,
        label="TESS",
        capsize=3,
        zorder=5,
    )
    ax.set(
        xlim=(2019.15, 2024.74),
        ylim=(-427, -101),
        ylabel="Seconds relative to the 2010 clock",
    )
    ax.grid(axis="y", alpha=0.3)
    ax.legend(
        loc="lower left",
        fontsize=9.7,
        ncol=1,
        handlelength=2.2,
        borderpad=0.2,
        labelspacing=0.32,
    )
    ax.text(
        0.97,
        0.95,
        "Fitted through 2017",
        transform=ax.transAxes,
        ha="right",
        va="top",
        size=10,
        color=muted,
    )
    ax.text(
        0,
        -0.19,
        "Bands show ±1 conditional error. Both fits adjust the underlying clock.",
        color=muted,
        size=9.6,
        transform=ax.transAxes,
    )


def sky(ax, s):
    title(ax, "C", "Gaia misses the predicted swing")
    y, x = profile_sky(s)
    # Bin on the model only. Retain each original scan in the fit.
    z = np.array_split(np.argsort(x), 8)
    rows = []
    for i in z:
        w = s.sig[i] ** -2
        a = np.average(x[i], weights=w)
        b = np.average(y[i], weights=w)
        groups, idx = np.unique(s.g[i], return_inverse=True)
        g = len(groups)
        sums = np.bincount(idx, weights=w * (y[i] - b))
        err = max(
            w.sum() ** -0.5, np.linalg.norm(sums) / w.sum() * np.sqrt(g / (g - 1))
        )
        rows.append([a, b, err])
    a, b, e = np.array(rows).T
    ax.plot([-0.82, 0.82], [-0.82, 0.82], c=red, label="Published orbit", lw=2)
    ax.axhline(0, color=muted, ls="--", label="No outer motion")
    ax.errorbar(
        a,
        b,
        yerr=e,
        fmt="o",
        color=blue,
        ms=7,
        capsize=4,
        label="Gaia, 17 visits per bin",
        zorder=5,
    )
    ax.set(
        xlim=(-0.79, 0.79),
        ylim=(-0.79, 0.79),
        xlabel="Required shift along Gaia’s scan (mas)",
        ylabel="Observed shift (mas)",
    )
    ax.legend(loc="upper left", fontsize=10, handlelength=2)
    ax.grid(alpha=0.22)
    ax.xaxis.set_major_locator(MultipleLocator(0.25))
    ax.yaxis.set_major_locator(MultipleLocator(0.25))
    ax.text(
        0.98,
        0.065,
        f"Best orientation still adds {s.constrained()[0]:.0f} to χ²",
        color=red,
        weight="bold",
        transform=ax.transAxes,
        ha="right",
        size=10,
    )


def compare(ax, s, g):
    title(ax, "D", "Elongated orbits are harder to rule out")
    costs = []
    for cap, last in [(0, 40), (0.3, 40), (0.6, 40), (0.8, 60)]:
        a, b = search_pair(g, s, 2, cap, (8, last))
        costs.append(b["cost"] - a["cost"])
    y = np.arange(4)
    ax.barh(y, costs, color=[red, "#cd8057", blue, blue], height=0.48)
    for i, a in enumerate(costs):
        ax.text(
            a + 3,
            i,
            f"{a:.1f}",
            va="center",
            size=11,
            weight="bold",
            bbox=dict(fc="white", ec="none", pad=1),
        )
    ax.axvline(25, ls=(0, (3, 2)), color=ink, lw=1.15)
    ax.text(29, 3.41, "25-point screen", size=9.7, color=muted, va="center")
    ax.set_yticks(y, ["Circle", "e ≤ 0.3", "e ≤ 0.6", "e ≤ 0.8*"])
    ax.set(
        xlim=(0, 177),
        ylim=(3.72, -0.58),
        xlabel="Extra χ² for requiring one orbit to fit both",
    )
    ax.grid(axis="x", alpha=0.24)
    ax.text(
        0.985,
        0.76,
        "Allow the inner clock to change",
        ha="right",
        size=9.7,
        color=muted,
        transform=ax.transAxes,
    )
    ax.text(
        0.985,
        0.081,
        "*8–60 years. Others 8–40.",
        ha="right",
        size=9.5,
        color=muted,
        transform=ax.transAxes,
    )


def main():
    s, z, f, d, g = read()
    fig = plt.figure(figsize=(13, 9.3), facecolor="white")
    fig.text(
        0.063,
        0.945,
        "DE CVn   /   An eclipse pattern without the predicted wobble",
        size=20.5,
        weight="bold",
    )
    fig.text(
        0.063,
        0.904,
        "A revised clock tracks later eclipses. Gaia rules out the circular orbit proposed to explain them.",
        size=13,
        color=muted,
    )
    axs = fig.subplots(2, 2)
    fig.subplots_adjust(
        left=0.083, right=0.968, top=0.82, bottom=0.115, hspace=0.55, wspace=0.275
    )
    schematic(axs[0, 0], s)
    timing(axs[0, 1], d, f)
    sky(axs[1, 0], s)
    compare(axs[1, 1], s, g)
    fig.text(
        0.083,
        0.025,
        "C removes position, proper motion, parallax and the inner binary from both axes.  1 mas = 0.001 arcsecond.  D tests compatibility, not a planet detection.",
        size=9.65,
        color=muted,
    )
    fig.savefig(ROOT / "orbit.png", dpi=180, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    main()
