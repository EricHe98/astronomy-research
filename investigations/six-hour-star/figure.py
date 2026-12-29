"""One figure drawn directly from the compact evidence. No network or archive imports."""

from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
from model import (
    F,
    TAU,
    delaydata,
    design,
    ls,
    scrub,
    table,
    timing,
    away,
    part,
    forward,
)
from physics import geometry
from ground import gt

HERE = Path(__file__).resolve().parent
INK = "#132e41"
MUT = "#476072"
TEAL = "#00796d"
CORAL = "#bd4a27"
GRID = "#dce4e8"
GOLD = "#d39022"
VIOLET = "#835598"
COL = [TEAL, CORAL]


def panel(ax, tag, text):
    ax.set_title(text, loc="left", weight="bold", pad=16, color=INK, fontsize=14)
    ax.text(
        -0.09,
        1.085,
        tag,
        transform=ax.transAxes,
        fontsize=13,
        weight="bold",
        color=TEAL,
        ha="center",
        va="center",
    )
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=3)
    for k in ["top", "right"]:
        ax.spines[k].set_visible(False)


def folded(x, d):
    # Equal-weight event means in bins, after subtracting only the fitted
    # quartic. The reference predicts phase and scale for each eclipse.
    out = []
    ref = []
    for row in d[d[:, 0] >= 94]:
        t, y = x[x[:, 1] == row[0]][:, [0, 2]].T
        k = abs(t - row[3]) < 0.375
        X = design(t[k], F, 3, 4)
        flux = (y[k] - X[:, :5] @ ls(X, y[k])[:5]) / row[6]
        q = ((t[k] - row[3]) * F + row[10]) % 1
        b = np.floor(q * 12).astype(int)
        out.append([np.mean(flux[b == j]) for j in range(12)])
        g = away(t)
        v = part(t[g], y[g], F)
        w = v[:, 1] + 1j * v[:, 2]
        z = v[:, 4] + 1j * v[:, 5]
        good = v[:, 3] < 0.15 * np.median(abs(w))
        ref.append(z[good].mean() * np.exp(-2j * np.angle(w[good].mean())) / row[6])
    return np.array(out), np.mean(ref)


def eclipse(ax, d):
    panel(ax, "B", "All 17 qualifying eclipses")
    ax.set_ylim(0.04, 1.69)
    ax.set_xlim(-0.7, 1.7)
    ax.set_xticks([0, 1], ["A in front", "A behind B"])
    ax.set_ylabel("Wave amplitude / usual amplitude")
    ax.axhline(1, ls="--", c=MUT, lw=1.2)
    ax.text(1.66, 1.025, "unchanged", color=MUT, ha="right", fontsize=9)
    for l in [0, 1]:
        a = d[d[:, 2] == l]
        X = np.linspace(l - 0.36, l + 0.36, len(a))
        for mask, col in [(a[:, 0] < 94, "white"), (a[:, 0] >= 94, COL[l])]:
            ax.scatter(
                X[mask],
                a[mask, 7],
                s=59,
                facecolor=col,
                edgecolor=COL[l],
                linewidth=1.7,
                zorder=4,
            )
        # Radius ratio is measured in continuum models. Sky separation is schematic.
        loc = ax.inset_axes([0.292 + 0.41667 * l - 0.062, 0.802, 0.124, 0.19])
        loc.set(xlim=(-1.42, 1.42), ylim=(-1.1, 1.1), aspect="equal")
        loc.axis("off")
        for who in ([1, 0] if l == 0 else [0, 1]):
            loc.add_patch(
                Circle(
                    ([-0.36, 0.54][who], 0),
                    [0.94, 0.63][who],
                    fc=[GOLD, INK][who],
                    ec="white",
                    lw=1.1,
                )
            )
        loc.text(
            -0.58,
            0,
            "A",
            color="white",
            ha="center",
            va="center",
            fontsize=10,
            weight="bold",
        )
        loc.text(
            0.85 if not l else 0.58,
            0,
            "B",
            color="white",
            ha="center",
            va="center",
            fontsize=9,
            weight="bold",
        )
    m = geometry()[1, 2]
    ax.plot([0.57, 1.43], [m, m], color=GOLD, lw=2, zorder=1)
    ax.text(
        1,
        0.47,
        f"Simple eclipse of A     {m:.2f}",
        ha="center",
        color="#855600",
        fontsize=10,
    )
    ax.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                markerfacecolor=c,
                color=INK,
                ls="",
                label=h,
                markersize=7,
            )
            for c, h in [("white", "2018–23"), (INK, "2025 test")]
        ],
        loc="lower center",
        ncol=2,
        frameon=False,
        fontsize=10,
    )


def draw():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "axes.edgecolor": "#95a9b4",
            "text.color": INK,
            "xtick.color": MUT,
            "ytick.color": MUT,
            "axes.labelcolor": INK,
            "axes.labelpad": 7,
        }
    )
    with np.load(HERE / "photometry.npz", allow_pickle=False) as data:
        x = data["tess"]
        z = scrub(x)
        d = table(z)
        g = data["sub_ref"].copy()
    fig, axes = plt.subplots(2, 2, figsize=(14.6, 10.2))
    fig.subplots_adjust(
        left=0.081, bottom=0.112, right=0.97, top=0.835, hspace=0.48, wspace=0.225
    )
    fig.text(
        0.051,
        0.945,
        "HD 5980     /     A six-hour wave fades when star A passes behind",
        weight="bold",
        fontsize=21,
    )
    fig.text(
        0.052,
        0.904,
        "TESS saw the wave in both eclipses. Only one consistently took away about a third of its amplitude.",
        fontsize=13,
        color=MUT,
    )
    a, b, c, e = axes.ravel()
    panel(a, "A", "The seven eclipses in the 2025 test")
    y, h = folded(z, d)
    xx = (np.arange(12) + 0.5) / 12
    u = np.linspace(0, 1, 300)
    a.plot(
        u,
        np.cos(TAU * u) + (np.exp(-2j * TAU * u) * h).real,
        c=MUT,
        ls="--",
        lw=1.4,
        label="Usual wave¹",
    )
    for j, label in enumerate(["A in front", "A behind B"]):
        sub = y[d[d[:, 0] >= 94, 2] == j]
        a.errorbar(
            xx + (j - 0.5) * 0.009,
            sub.mean(axis=0),
            yerr=sub.std(axis=0, ddof=1),
            fmt=["o-", "s-"][j],
            color=COL[j],
            lw=1.7,
            elinewidth=1.1,
            ms=5.5,
            capsize=2,
            label=label,
        )
    a.set(
        xlabel="Phase of the six-hour wave",
        ylabel="Flux change / usual amplitude",
        xlim=(0, 1),
        ylim=(-1.62, 1.85),
    )
    a.legend(ncol=3, fontsize=9.5, loc="upper center", frameon=False, columnspacing=1.1)
    eclipse(b, d)
    panel(c, "C", "Arrival times still allow another star")
    t, s, y, err, B, Q, D, T, L = timing(delaydata(x[x[:, 1] >= 94]), full=True)
    c.errorbar(
        t,
        L * err,
        yerr=err,
        fmt="o",
        ms=4,
        elinewidth=0.9,
        capsize=1.5,
        color=MUT,
        alpha=0.76,
        label="2025 timing",
    )
    for idx, color, name, style in [
        (0, TEAL, "On A", "-"),
        (4, VIOLET, "On D (2×)", "--"),
    ]:
        grid = np.linspace(t.min(), t.max(), 401)
        vector = np.array([1, 0] if idx == 0 else [0, -2])
        beta = ls(B / err[:, None], (forward(t) @ vector) / err)
        curve = (
            forward(grid) @ vector - np.c_[np.ones(len(grid)), grid - t.mean()] @ beta
        )
        c.plot(grid, curve, ls=style, lw=2.2, c=color, label=name)
    c.axhline(0, lw=0.7, c=INK)
    c.set(
        xlabel="Barycentric day − 2,457,000",
        ylabel="Delay after removing a linear trend (s)",
    )
    c.set_ylim(
        min(-920, np.min((L - 1) * err) - 60), max(1350, np.max((L + 1) * err) + 380)
    )
    c.legend(frameon=False, ncol=3, fontsize=9.5, loc="upper center")
    panel(e, "D", "A ground check with ASAS-SN")
    G = [gt(x, g, ecl=w, l=l) for w, l in [(None, 0), (0.375, 0), (0.375, 1)]]
    v = np.array([a[2][0] for a in G])
    dy = np.array([max(a[3][0], a[4][0]) for a in G])
    e.axhline(0, c=INK, lw=0.9)
    e.axhline(v[0], c=MUT, ls="--", lw=1.2)
    for i, col in enumerate([INK, TEAL, CORAL]):
        e.errorbar(i, v[i], yerr=dy[i], fmt="o", color=col, ms=8, lw=2, capsize=5)
        e.text(
            i,
            v[i] + dy[i] + 0.09,
            f"{v[i]:+.2f} ± {dy[i]:.2f}",
            color=col,
            ha="center",
            fontsize=10,
            weight="bold",
        )
    e.set(
        xlim=(-0.55, 2.55), ylim=(-0.74, 1.51), ylabel="In-phase component in g (mJy)"
    )
    e.set_xticks([0, 1, 2], ["Outside eclipse", "A in front", "A behind B"])
    e.text(
        1,
        -0.63,
        "Negative means opposite phase, not negative brightness.",
        color=MUT,
        fontsize=9.5,
        ha="center",
    )
    fig.text(
        0.052,
        0.041,
        "¹ Fundamental and second harmonic outside eclipse. Bars show scatter across eclipses (A), working timing errors (C) and clustered errors (D).",
        color=MUT,
        fontsize=10,
    )
    fig.text(
        0.052,
        0.018,
        "Gold denotes A in the sketches. The disks illustrate a possible geometry. Winds can also change the light we receive.",
        color=MUT,
        fontsize=10,
    )
    fig.savefig(HERE / "eclipses.png", dpi=165, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    draw()
