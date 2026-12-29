"""Draw the two-clock comparison directly from the reduced measurements."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from verify import HERE, load, data
from sensitivity import joint, rivals, velocities
from compare import differences, fit
from orbits import STAR, state
from common import curvature

INK = "#152b40"
GREY = "#596d7e"
SEA = "#067d77"
GOLD = "#bd550d"
PLUM = "#805085"
LIGHT = "#e4e9ec"


def style(ax, title, tag):
    ax.set_title(title, loc="left", fontsize=12, fontweight="bold", pad=13, color=INK)
    ax.text(
        -0.065 if tag == "D" else -0.125,
        1.048,
        tag,
        fontsize=11,
        color=SEA,
        fontweight="bold",
        transform=ax.transAxes,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#b2bfc9")
    ax.tick_params(length=2, color=GREY, labelcolor=GREY)
    ax.grid(axis="y", color=LIGHT, lw=0.6)
    ax.set_axisbelow(True)


def year(t):
    return 2000.0 + (t - 1544.5) / 365.25


def draw_system(ax):
    style(ax, "Why the interval changes", "A")
    ax.axis("off")
    s = STAR[34]
    t = np.linspace(0, s.binary[0], 600)
    e = s.binary
    # Face-on view, components relative to the barycentre.
    for i, (col, scale) in enumerate([(GREY, 0.0), (SEA, 22.0)]):
        x, y = state((*e[:4], 0.0, 0.0), sum(s.m), t)[:2]
        ang = np.deg2rad(scale)
        xx = x * np.cos(ang) - y * np.sin(ang)
        yy = x * np.sin(ang) + y * np.cos(ang)
        for side, m in zip([-1, 1], s.m[::-1]):
            ax.plot(
                xx * side * m / sum(s.m),
                yy * side * m / sum(s.m),
                color=col,
                ls=["--", "-"][i],
                lw=[1.1, 1.6][i],
            )
        if i:
            j = np.where(np.diff(np.sign(xx)) != 0)[0][0]
            for side, m, c in zip([-1, 1], s.m[::-1], [GOLD, "#f4b543"]):
                ax.scatter(
                    0,
                    yy[j] * side * m / sum(s.m),
                    color=c,
                    s=123,
                    edgecolor=INK,
                    lw=0.7,
                    zorder=6,
                )
    ax.plot([0, 0], [-0.174, 0.21], color=GREY, ls=":", lw=1)
    ax.annotate(
        "To Earth",
        xy=(0, 0.21),
        xytext=(0.044, 0.193),
        arrowprops=dict(arrowstyle="->", color=INK),
        fontsize=9,
    )
    ax.text(
        -0.212,
        -0.228,
        "Kepler-34 from above. Orbit turn exaggerated.\nThe planet pulls on the stars as they circle.",
        fontsize=9,
        color=GREY,
    )
    ax.text(0.223, 0.125, "Later", ha="right", color=SEA, fontweight="bold")
    ax.text(0.228, 0.062, "Earlier", ha="right", color=GREY)
    ax.set(xlim=(-0.227, 0.227), ylim=(-0.238, 0.23), aspect="equal")


def pairs(ax, d, n, tag):
    style(ax, f"Kepler-{n}  ·  change in eclipse spacing", tag)
    K, T, P = data(d, n, True)
    D = differences(K, T, P)
    x = year(D[:, 1])
    v = D[:, 4:] / 60.0
    ax.axhline(0, color=GREY, lw=1, ls=":", label="No turn")
    ax.plot(
        x,
        v[:, 2],
        ls="--",
        marker="s",
        ms=4,
        lw=1.5,
        color=GOLD,
        label="Relativity alone",
    )
    ax.plot(
        x, v[:, 3], color=SEA, lw=1.8, ms=5, marker="D", label="Relativity + planet"
    )
    ax.errorbar(
        x,
        v[:, 1],
        v[:, 0],
        fmt="o",
        color=INK,
        ms=6,
        mec="white",
        mew=0.7,
        capsize=3,
        zorder=4,
        label="TESS",
    )
    ax.set(
        xlim=(2019.12, 2025.1),
        xticks=[2020, 2022, 2024],
        ylim=(-17.6, 2.5),
        ylabel="Change (minutes)",
    )
    if n == 35:
        ax.legend(
            ncol=2, loc="lower left", fontsize=8.6, columnspacing=0.8, handlelength=1.9
        )


def common_change(ax, d):
    style(ax, "Kepler-35  ·  both eclipses arrive early in TESS", "D")
    K, T, P = data(d, 35, True)
    X, y, e, g, b = curvature(K, T, P, return_data=True)
    base = fit(X[g < 100, :-1], y[g < 100], e[g < 100])
    x = X[:, 2]
    t = np.r_[K.t, T.t]
    h = rivals(K, T, P)[2][0]
    path = np.column_stack([X[:, :-1], np.maximum(x - h, 0.0)])
    w = e
    for _ in range(12):
        a = fit(path, y, w)
        z = (y - path @ a) / e
        w = e * (1 + (z / 2.5) ** 2) ** 0.25
    zero = X[:, :-1] @ base
    y = y - zero
    # Draw only the common timing terms, with type intercepts averaged.
    # Subtract the corresponding refit to the planet and type terms from points.
    delta = X[:, :2] @ (b[:2] - base[:2]) + X[:, 3] * (b[3] - base[3])
    y = y - delta
    ax.axhline(0, ls=":", color=GREY)
    ax.axvspan(2013.37, 2019.54, color="#f2f4f5", lw=0)
    ax.text(2016.4, 1.1, "Mission gap", ha="center", color=GREY, fontsize=9)
    for kind, m, c, name, dx in [
        (0, "o", INK, "Primary", -0.07),
        (1, "s", PLUM, "Secondary", 0.07),
    ]:
        for j in np.unique(g):
            take = (g == j) & (X[:, kind] == 1)
            if not np.any(take):
                continue
            wt = e[take] ** -2
            mu = np.average(y[take], weights=wt)
            err = max(
                wt.sum() ** -0.5, np.std(y[take]) / np.sqrt(max(1, take.sum() - 1))
            )
            ax.errorbar(
                year(np.average(t[take], weights=wt)) + dx,
                mu / 60.0,
                err / 60.0,
                fmt=m,
                color=c,
                ms=4 if j < 100 else 6,
                capsize=2,
                label=name,
            )
    grid = np.linspace(min(x), max(x), 100)
    yrs = year(5550.0 + grid * 365.25)
    # Formal uncertainty on the fitted common quadratic and slope.
    Z = np.column_stack([grid, grid**2])
    err2 = np.hypot(1.0, (X @ b - (y + delta + zero)) / e / 2.5)
    W = 1 / (err2 * e**2)
    cov = np.linalg.inv(X.T @ (X * W[:, None]))[np.ix_([2, -1], [2, -1])]
    sigma = np.sqrt(np.sum((Z @ cov) * Z, axis=1)) / 60.0
    pred = ((b[2] - base[2]) * grid + b[-1] * grid**2) / 60.0
    ax.fill_between(yrs, pred - sigma, pred + sigma, color=SEA, alpha=0.16, lw=0)
    ax.plot(
        yrs,
        ((b[2] - base[2]) * grid + b[-1] * grid**2) / 60.0,
        c=SEA,
        lw=2,
        label="Smooth change",
    )
    ax.plot(
        yrs,
        (
            (a[2] - base[2]) * grid
            + a[-1] * np.maximum(grid - h, 0.0)
            + np.mean(a[:2] - b[:2])
        )
        / 60.0,
        color=GOLD,
        ls="--",
        lw=1.5,
        label="One period change",
    )
    # The ZTF score tests the same pair of space forecasts on other photons.
    from ground import sample, predictions_z, fitground

    z = sample(35, d["ztf35"])
    pred = predictions_z(z, K, T, [None, *d["extend35"]])
    a = fitground(35, z, pred)
    ax.text(
        0.022,
        0.91,
        f"ZTF measures {a[3]:.2f} ± {a[4]:.2f} of the extra drift",
        color=PLUM,
        transform=ax.transAxes,
        fontsize=9.4,
        fontweight="bold",
    )
    ax.set(
        xlim=(2008.8, 2025.45),
        xticks=[2010, 2013, 2016, 2019, 2022, 2024],
        ylabel="Time left over (minutes)",
    )
    h, l = ax.get_legend_handles_labels()
    by = dict(zip(l, h))
    ax.legend(
        by.values(),
        by.keys(),
        loc="lower left",
        fontsize=8.7,
        ncol=2,
        columnspacing=1.0,
    )


def keck(ax, d):
    style(ax, "Keck  ·  is the pair approaching faster?", "E")
    for n, dx, c in [(34, -0.13, GREY), (35, 0.13, SEA)]:
        rv = d[f"keck{n}"]
        avg, sd, delta, err, take = velocities(n, rv)
        years = np.array([2018.89, 2019.95, 2021.66] if n == 34 else [2018.89, 2021.66])
        ax.errorbar(
            years[take] + dx,
            delta[take, 0],
            err[take],
            fmt="o",
            mec="white",
            ms=7,
            capsize=3,
            color=c,
            label=f"Kepler-{n}",
        )
    ax.axhline(0, c=GREY, ls=":", lw=1)
    t = np.array([2018.0, 2022.6])
    ax.plot(
        t,
        -0.0296 * (t - 2011.74),
        color=GOLD,
        ls="--",
        label="Kepler-35 if accelerating",
    )
    ax.fill_between(
        t, -0.0337 * (t - 2011.74), -0.0255 * (t - 2011.74), color=GOLD, alpha=0.16
    )
    ax.set(
        ylabel="Change since 2011 (km/s)",
        xlim=(2018, 2022.6),
        xticks=[2019, 2020, 2021, 2022],
        ylim=(-0.99, 0.73),
    )
    ax.legend(frameon=False, loc="upper center", ncol=1, fontsize=8.4)


def main():
    d = load()
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "legend.frameon": False,
        }
    )
    fig = plt.figure(figsize=(14.7, 8.8), facecolor="white")
    g = fig.add_gridspec(
        2,
        3,
        left=0.065,
        right=0.979,
        top=0.828,
        bottom=0.113,
        hspace=0.41,
        wspace=0.29,
        width_ratios=[0.93, 1.12, 1.12],
    )
    fig.text(
        0.035,
        0.941,
        "Two planets and the changing rhythm of four suns",
        fontsize=23,
        fontweight="bold",
    )
    fig.text(
        0.035,
        0.893,
        "In both systems, the second eclipse comes sooner after the first than relativity alone predicts. Kepler-35 has a second timing puzzle.",
        fontsize=12,
        color=GREY,
    )
    draw_system(fig.add_subplot(g[0, 0]))
    pairs(fig.add_subplot(g[0, 1]), d, 34, "B")
    pairs(fig.add_subplot(g[0, 2]), d, 35, "C")
    common_change(fig.add_subplot(g[1, :2]), d)
    keck(fig.add_subplot(g[1, 2]), d)
    fig.text(
        0.035,
        0.042,
        "B–C   TESS seasons relative to Kepler. Lines join sampled forecasts.     D   Quarter and season means with the planet term removed.     E   One night per late point.",
        color=GREY,
        fontsize=10,
    )
    fig.savefig(HERE / "eclipses.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
