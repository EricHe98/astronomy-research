"""Draw only from the tracked observations, with fits recomputed."""

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from verify import DIR, KMS, data
from motion import fit, centers, velocity, T0, DEG, Y, event_pred
from reserve import inner
from compare import events
from front import primary
from occult import occultation, H

ink = "#172f45"
teal = "#008577"
brick = "#be502b"
soft = "#5a6d7e"
grey = "#d7e0e6"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": ink,
        "text.color": ink,
        "xtick.color": soft,
        "ytick.color": soft,
        "axes.edgecolor": "#abb9c3",
        "font.size": 10,
        "axes.labelsize": 10,
    }
)


def title(ax, l, s):
    ax.set_title(l + "    " + s, pad=10, fontsize=12.3, loc="left", fontweight="bold")
    ax.set_axisbelow(True)
    ax.grid(color=grey, lw=0.56, axis="y", alpha=0.68)


def orbit(ax, theta, obs):
    title(ax, "A", "How the outer orbit turned")
    ax.axis("off")
    ax.set_aspect("equal")
    u = np.linspace(0, 2 * np.pi, 400)
    e = theta[2]
    ax.axvline(0, color=grey, ls=":", lw=1.3)
    for t, c, label in [(T0, brick, "2014"), (obs, teal, "2025")]:
        w = (theta[1] + (t - T0) / Y * theta[3]) * DEG
        x = np.cos(u) - e
        y = np.sin(u) * np.sqrt(1 - e * e)
        X = x * np.cos(w) - y * np.sin(w)
        Z = x * np.sin(w) + y * np.cos(w)
        ax.plot(X, Z, color=c, lw=2.2)
        ax.plot([0, X[0]], [0, Z[0]], color=c, lw=1.5, ls=":")
        ax.scatter(X[0], Z[0], color=c, s=38, zorder=4)
        ax.text(
            X[0] - 0.41,
            Z[0],
            label,
            va="center",
            ha="right",
            color=c,
            fontweight="bold",
        )
        if t > T0:
            zc = (1 - e * e) / (1 + e * np.sin(w))
            ax.scatter(
                [-0.052, 0.052],
                [zc, zc],
                s=[69, 59],
                c=teal,
                edgecolor="white",
                zorder=5,
            )
    ax.scatter(0, 0, s=150, c="#f5ac35", edgecolor="white", zorder=6)
    ax.text(0.12, 0, "Large star", va="center", fontsize=9)
    ax.text(0.67, 1.32, "Close pair", color=teal, fontsize=9)
    ax.text(
        -0.47,
        0,
        f"{theta[3]*(obs-T0)/Y:.0f}°",
        weight="bold",
        size=12,
        ha="center",
        va="center",
    )
    ax.annotate(
        "Toward observer",
        xy=(0, 1.27),
        xytext=(0, 1.54),
        ha="center",
        fontsize=9,
        arrowprops=dict(arrowstyle="<-", color=ink),
    )
    ax.text(
        0.02,
        -1.45,
        "Top view  •  dots on left mark closest approach",
        ha="center",
        fontsize=9,
        color=soft,
    )
    ax.set(xlim=(-1.63, 1.68), ylim=(-1.5, 1.64))


def speeds(ax, ev, p, p0, late):
    title(ax, "B", "The two crossings swapped speeds")
    idx = [0, 2, 4, 7, 8, 1, 3, 5, 6]
    y = np.array([9.4, 8.4, 7.4, 6.4, 5.4, 3.6, 2.6, 1.6, 0.6])
    markers = [
        "K2  •  2014",
        "K2  •  2014",
        "K2  •  2014",
        "CHEOPS  •  2023",
        "TESS  •  2025",
        "K2  •  2014",
        "K2  •  2014",
        "CHEOPS  •  2023",
        "CHEOPS  •  2023",
    ]
    for q, c, mark in [(p0, brick, "|"), (p, teal, "D")]:
        v = abs(event_pred(q, ev[:, 0])[1]) * KMS
        after = late[int(mark == "|")]
        v[5:8] = abs(event_pred(after, ev[5:8, 0])[1]) * KMS
        ax.plot(
            v[idx],
            y + 0.18,
            ls="",
            marker=mark,
            mew=2 if mark == "|" else 1,
            ms=9 if mark == "|" else 4.0,
            color=c,
            zorder=5,
        )
    ax.errorbar(
        abs(ev[idx, 1]) * KMS,
        y - 0.12,
        xerr=ev[idx, 3] * KMS,
        fmt="o",
        ms=4.6,
        capsize=2.3,
        lw=1.3,
        color=ink,
    )
    ax.set(
        yticks=y,
        yticklabels=markers,
        xlim=(46, 147),
        ylim=(-0.15, 10.1),
        xlabel="Speed across the sky at eclipse (km/s)",
    )
    ax.tick_params(axis="y", labelsize=8.7, length=0)
    ax.text(48, 7.3, "Pair\nbehind", weight="bold", va="center", fontsize=9.7)
    ax.text(48, 2.1, "Pair\nin front", weight="bold", va="center", fontsize=9.7)
    ax.axhline(4.5, color=grey)
    ax.legend(
        handles=[
            Line2D([], [], color=ink, marker="o", ms=4, label="Measured"),
            Line2D([], [], color=teal, ls="", marker="D", ms=4, label="Turning"),
            Line2D([], [], color=brick, ls="", marker="|", ms=9, mew=2, label="Fixed"),
        ],
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.015),
        fontsize=8.7,
        frameon=False,
        columnspacing=1,
        handletextpad=0.1,
    )
    ax.set_ylim(-0.2, 10.8)


def trace(ax, s, models, tc, lab):
    title(ax, lab, s)
    for n, (m, c) in enumerate(zip(models, [teal, brick])):
        t, y, z = m[3].T
        x = (t - tc) * 24
        # Show empirical six-minute residual scatter, not photon errors.
        if n == 0:
            ax.errorbar(
                x,
                y * 100,
                yerr=m[1] * 100,
                fmt="o",
                color=ink,
                ms=2.3,
                ecolor="#91a6b5",
                elinewidth=0.6,
                alpha=0.85,
            )
        for run in np.split(np.arange(len(t)), np.where(np.diff(x) > 0.18)[0] + 1):
            ax.plot(x[run], z[run] * 100, lw=1.8, color=c, ls="-" if n == 0 else "--")
    ax.set(ylabel="Relative light (%)", xlabel="Hours from fitted passage")
    ax.tick_params(labelsize=9)


def draw():
    d = data()
    rv, sky, tess = d["rv"], d["sky"], d["tess"]
    _, p, _ = fit(rv, sky)
    _, p0, _ = fit(rv, sky, 0)
    ev, _ = events(d, p)
    q = fit(rv, sky, k2=False, events=ev)[1]
    fig = plt.figure(figsize=(12.4, 12.6), facecolor="white")
    gs = fig.add_gridspec(
        3,
        2,
        height_ratios=[1.34, 1, 1],
        top=0.897,
        bottom=0.093,
        left=0.076,
        right=0.976,
        hspace=0.48,
        wspace=0.31,
    )
    axs = [fig.add_subplot(item) for item in gs]
    fig.text(
        0.052,
        0.960,
        "HD 144548   /   A quarter turn in eleven years",
        fontsize=22,
        fontweight="bold",
    )
    fig.text(
        0.053,
        0.930,
        "The close pair crossed faster behind its larger companion, but slower in front. The two changes test one orbit.",
        fontsize=11.5,
        color=soft,
    )
    orbit(axs[0], q, ev[-1, 0])
    late = [fit(rv, sky, r, late=(5965.10, 0.2273, 0.04, 0.017))[1] for r in (None, 0)]
    speeds(axs[1], ev, p, p0, late)
    tc = ev[-1, 0]
    tmodels = []
    cmodels = []
    for model, updated in zip([p, p0], late):
        ref = inner(tess, model)[0]
        speed = centers(model)[-1, 2]
        tmodels.append(
            min(
                [
                    occultation(
                        tess, 5965.1, ref + i, speed=speed, impact=0.012, free=False
                    )
                    for i in [0, H]
                ],
                key=lambda u: u[1],
            )
        )
        v = abs(centers(updated, 5239, 5244)[0, 2])
        cmodels.append(primary(d["ch3DEFAULT"], "C3", speed=v)[0])
    trace(axs[2], "TESS 2025  /  Pair behind", tmodels, tc, "C")
    trace(axs[3], "CHEOPS 2023  /  Pair in front", cmodels, ev[5, 0], "D")
    axs[2].set_xlim(-13.5, 13.5)
    axs[3].set_xlim(-7.4, 28)
    ax = axs[4]
    title(ax, "E", "Gaia velocities over five years")
    for model, c in [(p0, brick), (p, teal)]:
        s = np.hypot(rv[:, 2], 3)
        ax.errorbar(
            2009 + (rv[:, 0] - 0.5) / Y,
            rv[:, 1] - velocity(rv[:, 0], model),
            yerr=s,
            fmt="o" if c == teal else "x",
            ms=4,
            lw=0.9,
            color=c,
            alpha=0.87,
        )
    ax.axhline(0, color=ink, lw=0.9)
    ax.set(xlabel="Year", ylabel="Observed − model (km/s)")
    ax = axs[5]
    title(ax, "F", "Inner eclipses as a second clock")
    _, a, rt, z = inner(tess, p)
    _, _, rs, _ = inner(tess, p0)
    x = a[:, 1] - a[0, 1]
    # Remove the same observed linear ephemeris from both predicted curves.
    y = rt + z
    y -= np.polyval(np.polyfit(x, y, 1), x)
    ax.axvspan(5949.32 - a[0, 1], 5955.58 - a[0, 1], alpha=0.45, color=grey)
    ax.errorbar(x, y, yerr=1.93, fmt="o", ms=4, color=ink, lw=0.9, capsize=1.8)
    for r, c in [(rt, teal), (rs, brick)]:
        for j in np.split(np.arange(len(x)), np.where(np.diff(x) > 3)[0] + 1):
            ax.plot(x[j], y[j] - r[j], c=c, lw=2, ls="-" if c == teal else "--")
    ax.set(xlabel="Days since first timed TESS eclipse", ylabel="Timing residual (min)")
    fig.text(
        0.053,
        0.038,
        "Teal shows the turning orbit. Rust shows the fixed ellipse. Panels C and D let each model slide in time to test the shape alone.",
        fontsize=10,
        color=soft,
    )
    fig.text(
        0.053,
        0.019,
        "Points in C and D are six-minute bins with residual scatter. Shading in F marks missing coverage. The orbit sketch is not to scale.",
        fontsize=9.4,
        color=soft,
    )
    fig.savefig(DIR / "orbit.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    draw()
