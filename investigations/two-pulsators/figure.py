"""Redraw the measured time delays, out-of-sample astrometry and inferred geometry."""

import matplotlib.pyplot as plt
import numpy as np

from motion import AU, ellipse, fit, masses, model, solve, split
from pulses import modes
from uncertainty import draw
from verify import inputs

INK = "#122f48"
MUTED = "#4a6271"
A = "#006a87"
B = "#ad4730"
TEST = "#6b428e"
LIGHT = "#dce6e9"


def axstyle(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#bacbd2")
    ax.tick_params(length=3, color="#bacbd2", labelsize=9, pad=5)
    ax.set_axisbelow(True)
    ax.grid(color="#e6edef", lw=0.6)


def delays(ax, r, ph):
    t, _, b, sc, y, _ = modes(r, ph)
    grid = np.linspace(t.min(), t.max(), 600)
    delay = ellipse(grid, r)[1]
    # The signed line-of-sight conventions are set by matching the shorter
    # of the two median delays to component 1, not by apparent luminosity.
    good = sc < 0.15
    order = sorted([-1, 1], key=lambda j: abs(np.median(b[(np.sign(b) == j) & good])))
    ax.axhline(0, color="#8597a3", ls="--", lw=1)
    for j, sign in enumerate(order):
        use = (np.sign(b) == sign) & good
        c, marker, scale = [(A, "o", r.a1), (B, "^", r.a2)][j]
        group = y[:, use] / 60
        ax.scatter(
            np.repeat(t - 4900, use.sum()),
            group.ravel(),
            s=7,
            c=c,
            alpha=0.26,
            marker=marker,
            lw=0,
        )
        ax.plot(
            grid - 4900,
            sign * scale * delay / 60,
            c=c,
            lw=2.1,
            label=f"Star {j + 1}  ·  {use.sum()} modes",
        )
    ax.set(
        xlim=(-50, 1490),
        ylim=(-22, 22),
        xticks=[0, 350, 700, 1050, 1400],
        yticks=[-20, -10, 0, 10, 20],
        ylabel="Pulse delay (minutes)",
    )
    ax.legend(
        ncol=2,
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.28),
        fontsize=9,
        handlelength=1.15,
        columnspacing=1.25,
    )
    ax.set_xlabel("Kepler time (days since BJD 2454900)")


def prediction(ax, r, x):
    train = split(x)
    base = fit(x, r, "base", train=train).pred
    binary = fit(x, r, train=train).pred
    pred = binary - base
    data = x[:, 3] - base
    err = np.hypot(x[:, 4], 0.15)
    gain = np.sum(((data[~train]) ** 2 - (data - pred)[~train] ** 2) / err[~train] ** 2)
    ax.axhline(0, color="#626c70", ls="--", lw=1.2)
    ax.plot([-0.47, 0.47], [-0.47, 0.47], c=INK, lw=1.45)
    ax.scatter(pred[train], data[train], s=12, c="#97adb5", lw=0, alpha=0.7)
    ax.errorbar(
        pred[~train],
        data[~train],
        err[~train],
        fmt="o",
        color=TEST,
        ms=4.6,
        mec="white",
        mew=0.55,
        ecolor="#c1aacf",
        lw=0.82,
    )
    ax.text(
        0.04,
        0.94,
        f"Later visits   +{gain:.1f} gain",
        ha="left",
        va="top",
        color=TEST,
        fontweight="bold",
        fontsize=10,
        transform=ax.transAxes,
    )
    ax.text(
        0.97,
        0.07,
        "23 reserved  /  " + str(train.sum()) + " early",
        color=MUTED,
        fontsize=9,
        ha="right",
        transform=ax.transAxes,
    )
    ax.set(
        xlim=(-0.49, 0.49),
        ylim=(-0.62, 0.62),
        xlabel="Predicted shift (mas)",
        ylabel="Observed shift (mas)",
    )
    ax.text(
        0.5,
        -0.235,
        "Diagonal = binary     Dashed = single",
        fontsize=9,
        ha="center",
        transform=ax.transAxes,
        color=MUTED,
    )


def geometry(ax, r, x):
    tie = fit(x, r, "locked")
    b = solve(model(x, r, "locked", tie.ci), x[:, 3], np.hypot(x[:, 4], 0.15))[0]
    c, s = b[5:] / tie.axis
    u, v = ellipse(np.linspace(0, 1, 361) * r.P + r.tp - 2450000, r)
    north, east = c * u - tie.ci * s * v, s * u + tie.ci * c * v
    for j, scale in enumerate([r.a1, -r.a2]):
        factor = scale / AU / np.sqrt(1 - tie.ci**2)
        color = [A, B][j]
        ax.plot(-east * factor, north * factor, color=color, lw=1.8)
        ax.scatter(
            -east[0] * factor,
            north[0] * factor,
            marker=["o", "^"][j],
            s=55,
            c=color,
            edgecolor="white",
            lw=0.8,
            zorder=3,
        )
    ax.plot(
        -east * tie.axis / tie.plx,
        north * tie.axis / tie.plx,
        ls="--",
        color=TEST,
        lw=1.5,
    )
    ax.scatter(0, 0, color=INK, marker="+", s=58, lw=1.7, zorder=4)
    ax.set(
        xlim=(-2.35, 2.35),
        ylim=(-2.35, 2.35),
        xticks=[-2, -1, 0, 1, 2],
        yticks=[-2, -1, 0, 1, 2],
        xlabel="West (AU)",
        ylabel="North (AU)",
        aspect="equal",
    )
    f = fit(x, r)
    limits = np.percentile(draw(r, x, style="floor")[:, 1:3], [16, 84], axis=0)
    for j, m in enumerate(masses(r, f.ci)):
        ax.text(
            0.5,
            0.96 if j == 0 else 0.045,
            f"{m:.2f}  ({limits[0, j]:.2f}–{limits[1, j]:.2f})  M$_\\odot$",
            ha="center",
            va="center",
            color=[A, B][j],
            transform=ax.transAxes,
            fontsize=9.5,
            fontweight="bold",
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 1},
        )
    ax.text(
        0.5,
        -0.235,
        "Dashed = center of light",
        fontsize=9,
        ha="center",
        transform=ax.transAxes,
        color=MUTED,
    )


def repeat(ax, r, ph):
    from tess import SOURCE, centered, read

    with np.load(SOURCE) as packet:
        sector, t, f, sign, values = read(r, packet, ph, False)
    x, y = centered(r, sector, t, f, sign, values)
    ax.plot([-20, 20], [-20, 20], c=INK, lw=1.2)
    ax.axhline(0, color="#626c70", ls="--", lw=1)
    order = (-1, 1) if r.KIC == 9598448 else (1, -1)
    for j, direction in enumerate(order):
        m = np.sign(sign) == direction
        ax.scatter(x[:, m], y[:, m], c=[A, B][j], marker=["o", "^"][j],
                   s=33, linewidth=.5, edgecolors="white", alpha=.85)
    ax.set(xlim=(-20, 20), ylim=(-24, 24), xticks=[-15, 0, 15],
           yticks=[-20, -10, 0, 10, 20],
           xlabel="Predicted delay (minutes)", ylabel="TESS delay (minutes)")
    ax.text(.045, .96, f"{len(t)} sectors · {len(f)} modes",
            fontsize=9, va="top", color=MUTED, transform=ax.transAxes)
    ax.text(.5, -.235, "RMS about prediction " + f"{np.mean((x-y)**2)**.5:.1f} min",
            fontsize=9, ha="center", color=MUTED, transform=ax.transAxes)


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.labelcolor": INK,
            "text.color": INK,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
        }
    )
    d, z, _ = inputs()
    fig, axes = plt.subplots(
        2, 4, figsize=(18.2, 10.6), gridspec_kw={"width_ratios": [1.23, 1, .93, .98]}
    )
    fig.subplots_adjust(
        left=0.057, right=0.975, top=0.807, bottom=0.137, wspace=0.31, hspace=0.665
    )
    fig.text(
        0.034,
        0.948,
        "Weighing two stars that both keep time",
        fontsize=24,
        fontweight="bold",
    )
    fig.text(
        0.035,
        0.913,
        "Kepler saw opposite delays. Gaia measured the tilt. Years later TESS recovered both clocks clearly in the first binary only.",
        fontsize=12,
        color=MUTED,
    )
    for ax, h in zip(
        axes[0],
        [
            "A    Two clocks in one light curve",
            "B    Predicting later Gaia visits",
            "C    Projected orbits",
            "D    Did the clocks repeat?",
        ],
    ):
        fig.text(ax.get_position().x0, 0.86, h, fontsize=12, fontweight="bold")
    with np.load("pulses.npz") as ph:
        for row, k in enumerate([9598448, 4471379]):
            r = next(d[d.KIC == k].itertuples())
            x = z[str(k)]
            a, b, c, later = axes[row]
            for ax in axes[row]:
                axstyle(ax)
            delays(a, r, ph)
            prediction(b, r, x)
            geometry(c, r, x)
            repeat(later, r, ph)
            fig.text(
                0.057,
                a.get_position().y1 + 0.014,
                f"KIC {k}    /    {r.P:,.0f} days    /    tilt {np.degrees(np.arccos(fit(x, r).ci)):.1f}°",
                color=MUTED,
                fontsize=10.5,
                fontweight="bold",
            )
    fig.text(
        0.035,
        0.036,
        "A   Curves use the published light times.     B   Shifts relative to the early single-star fit, with 0.15 mas floor.     C   One of two orientations, markers at periastron.     D   Sector phases centered within each mode. Diagonal = prediction, dashed = no delay.",
        color=MUTED,
        fontsize=9,
    )
    fig.text(
        0.035,
        0.015,
        "Mass ranges show the 16th–84th percentiles under the full noise floor. The longer-period pair gives the tighter masses. The second pair has a long high-mass tail.",
        color=MUTED,
        fontsize=9,
    )
    fig.savefig("orbits.png", dpi=180, facecolor="white")


if __name__ == "__main__":
    main()
