"""Render from the same ledgers the offline verification checks."""

import csv

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle, Ellipse
from matplotlib.ticker import MultipleLocator

from checks import SECS, fold
from edges import load
from physics import EPOCHS, RATE, REFERENCE, width
from stats import season, stats

ink = "#132e47"
blue = "#235696"
teal = "#006e66"
rust = "#af481e"
slate = "#4c6371"
rule = "#d9e3e8"
mpl.rcParams.update(
    {
        "font.size": 11,
        "axes.labelcolor": ink,
        "text.color": ink,
        "axes.edgecolor": rule,
        "xtick.color": slate,
        "ytick.color": slate,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "legend.frameon": False,
        "legend.fontsize": 10,
        "font.family": "DejaVu Sans",
        "axes.axisbelow": True,
    }
)


def panel(ax, letter, title):
    ax.set_title(f"{letter}     {title}", fontsize=14, pad=14)
    ax.grid(axis="y", color=rule, lw=0.8)
    ax.tick_params(length=3)


def shadow(ax):
    panel(ax, "A", "The path inferred from stellar spectra")
    from datetime import date

    t = [
        (date.fromisoformat(s) - date(2014, 1, 1)).days / 365.25 + 2014
        for s in [
            "2014-11-14",
            "2015-11-06",
            "2016-06-12",
            "2017-08-01",
            "2018-07-03",
            "2018-07-21",
            "2019-06-22",
        ]
    ]
    y = np.array([0.1176, 0.1297, 0.1766, 0.1912, 0.1873, 0.1954, 0.2004])
    lo = np.array([0.0037, 0.0059, 0.0052, 0.0033, 0.001, 0.0033, 0.0045])
    hi = np.array([0.0057, 0.0085, 0.0047, 0.0039, 0.0009, 0.0038, 0.0006])
    for idx, name, color, mark in [
        ([0, 1, 2], "TRES", blue, "o"),
        ([3, 5], "HARPS-N", rust, "s"),
        ([4, 6], "PEPSI", teal, "D"),
    ]:
        ax.errorbar(
            np.array(t)[idx],
            y[idx],
            np.maximum(np.array([lo, hi])[:, idx], .010),  # Stephan precession floor
            color=color,
            marker=mark,
            label=name,
            ls="none",
            capsize=3,
            ms=6,
        )
    ax.set(
        xlim=(2014.4, 2019.98),
        ylim=(0.102, 0.218),
        ylabel="Offset from center (stellar radii)",
        xlabel="Stephan et al. (2022)  ·  year  ·  errors ≥0.01",
    )
    ax.legend(loc="upper left", handletextpad=0.3)
    ia = ax.inset_axes([0.54, 0.045, 0.44, 0.46])
    ia.set_aspect("equal")
    ia.axis("off")
    ia.set(xlim=(-1.15, 2.4), ylim=(-1.1, 1.1))
    ia.add_patch(Ellipse((0, 0), 1.917, 2, fc="#fff0cf", ec="#b89755"))
    ia.plot([-0.95, 0.95], [0, 0], color="#b89755", ls=":", lw=1)
    for b, c, l, xx, yy in [
        (0.118, blue, "2014", -0.48, 0.36),
        (0.20, teal, "2019", 0.44, -0.65),
    ]:
        ia.plot([-0.93, 0.93], [-b, -b], lw=1.4, color=c)
        ia.add_patch(Circle((xx, -b), 0.081, fc=c))
        ia.annotate(
            l,
            (0.7, -b),
            (1.18, yy),
            color=c,
            fontsize=9,
            va="center",
            arrowprops={"arrowstyle": "-", "color": c, "lw": 0.8},
        )
    ia.text(0, 0.59, "Star", ha="center", fontsize=9)


def forecast(ax, st):
    panel(ax, "B", "Both 2024 sectors show shorter transits")
    tt = 2019.0 + (np.array([st["K", s][1][0] for s in SECS]) - 1484.5) / 365.25
    y = np.array([st["K", s][1][1] for s in SECS])
    err = np.array([st["K", s][2][1] for s in SECS])
    b, u = season(st, "K", [14, 15])
    dt = (EPOCHS - REFERENCE) / 365.25
    ax.axvspan(2024.0, 2024.86, color="#e3f3f0", zorder=-1)
    ax.axhline(b[1], color=slate, lw=1.5, ls="--", label="Fixed path")

    def pred(r):
        return b[1] + width(0.2 + dt * r) - width(0.2)

    for r, c, l, dash in [
        (RATE, blue, "Toward limb", "-"),
        (-RATE, rust, "Toward center", ":"),
    ]:
        ax.fill_between(
            tt,
            pred(r + 0.0025) - u[1],
            pred(r - 0.0025) + u[1],
            color=c,
            alpha=0.09,
            lw=0,
        )
        ax.plot(tt, pred(r), ls=dash, lw=2, color=c, label=l)
    for j in range(6):
        ax.errorbar(
            tt[j],
            y[j],
            err[j],
            fmt="o",
            color=ink if j < 4 else teal,
            ms=6,
            capsize=3,
            zorder=4,
        )
        ax.annotate(
            str(SECS[j]),
            (tt[j], y[j]),
            xytext=[(-15, 2), (6, 3), (4, 6), (5, 6), (-17, 4), (5, 5)][j],
            textcoords="offset points",
            fontsize=9,
            fontweight="bold",
        )
    ax.legend(loc="lower left", labelspacing=0.3)
    ax.set(
        xlabel="Year  ·  each point is one TESS sector",
        ylabel="Edge separation (min)",
        ylim=(205.85, 215.0),
        xlim=(2019.03, 2025),
    )
    ax.set_xticks(np.arange(2020, 2025))


def curves(ax, d, x):
    panel(ax, "C", "The edges move inward on both sides")
    z = fold(d, x)
    bins = np.arange(-24.0, 25.0, 3.0)
    grid = (bins[1:] + bins[:-1]) / 2
    for side, txt, color, shift in [
        (-1, "Entry", blue, -0.28),
        (1, "Exit", teal, 0.28),
    ]:
        mus, errs = [], []
        for ss in (SECS[:2], SECS[-2:]):
            means, variances = [], []
            for s in ss:
                rows = []
                for t, y in z[s, side]:
                    norm = np.median(y[t < -23])
                    a = np.histogram(t, bins, weights=y / norm)[0]
                    n = np.histogram(t, bins)[0]
                    rows.append(
                        np.divide(a, n, out=np.full(len(n), np.nan), where=n > 0)
                    )
                rows = np.array(rows)
                means.append(np.nanmean(rows, 0))
                variances.append(np.nanvar(rows, 0, ddof=1) / np.isfinite(rows).sum(0))
            mus.append(np.mean(means, 0))
            errs.append(
                np.maximum(
                    abs(means[0] - means[1]) / 2, np.sqrt(np.sum(variances, 0)) / 2
                )
            )
        ax.errorbar(
            grid + shift,
            (mus[0] - mus[1]) * 100,
            np.hypot(*errs) * 100,
            fmt="o" if side < 0 else "s",
            ms=4,
            color=color,
            label=txt,
            alpha=0.94,
            capsize=2,
        )
    ax.axhline(0, color=slate, ls="--", lw=1.5, label="No change")
    from edges import step

    xx = np.linspace(-24, 24, 200)

    def f(t):
        return step(t, -2.0, 10.5, np.arange(-2, 3) * 0.4)[0]

    ax.plot(
        xx, 100 * (f(xx) - f(xx + 1.63)), color=rust, lw=1.8, label="1.63 min inward"
    )
    ax.set(
        xlabel="Minutes outward from nominal edge",
        ylabel="Less light blocked in 2024\n(% of local step)",
    )
    ax.legend(ncol=2, loc="upper left", columnspacing=1, handletextpad=0.5)
    ax.set_ylim(-6, 17)


def planted(ax, st):
    panel(ax, "D", "Can a fixed path mimic the change?")
    data = np.loadtxt("injections.csv", delimiter=",", skiprows=1)
    for j, (rows, col) in enumerate(zip(np.split(data, 2), [slate, blue])):
        ax.scatter(
            rows[:, 3],
            2 - j + np.linspace(-0.18, 0.18, len(rows)),
            color=col,
            s=26,
            alpha=0.8,
        )
    ax.axvline(0, color=slate, lw=1, ls="--")
    a, u = season(st, "K", [14, 15])
    b, v = season(st, "K", [75, 82])
    ax.errorbar(
        b[1] - a[1],
        0,
        np.array([0.0]),
        np.hypot(u[1], v[1]),
        fmt="D",
        capsize=5,
        ms=7,
        color=teal,
        lw=2.5,
    )
    ax.text(
        -1.78,
        0.01,
        f"{b[1]-a[1]:.2f} ± {np.hypot(u[1], v[1]):.2f} min".replace("-", "−"),
        va="center",
        color=teal,
        fontweight="bold",
        fontsize=11,
    )
    ax.text(-4.35, 2.02, "14 fixed paths", va="center", color=slate)
    ax.text(-2.29, 1.02, "14 moving paths", va="center", color=blue)
    ax.text(-4.35, 0.01, "TESS", va="center", color=teal, fontweight="bold")
    ax.set(
        xlim=(-4.55, 1.18),
        ylim=(-0.5, 2.5),
        xlabel="Change in width, 2024 minus 2019 (min)",
    )
    ax.set_yticks([0, 1, 2], ["", "", ""])
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.tick_params(axis="y", length=0)


def main():
    with open("events.csv") as f:
        x = {
            (r[0], int(r[1]), int(r[2])): np.array([r[3], *r[5:]], float)
            for r in list(csv.reader(f))[1:]
            if r[4] == "fit"
        }
    st = stats(x)
    data = {k: v for k, v in load().items() if k[0] == "K"}
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(13.2, 9.1), dpi=175)
    fig.subplots_adjust(
        left=0.094, right=0.975, bottom=0.115, top=0.815, wspace=0.24, hspace=0.46
    )
    fig.text(
        0.042,
        0.937,
        "KELT-9 b   /   A shorter crossing of a fast-spinning star",
        weight="bold",
        fontsize=23,
    )
    fig.text(
        0.043,
        0.89,
        "Probable path change    •    92 transits timed    •    33 reserved for the 2024 test    •    2.6–3.6 minutes shorter across fits",
        fontsize=13,
        color=slate,
    )
    shadow(a)
    forecast(b, st)
    curves(c, data, x)
    planted(d, st)
    fig.text(
        0.045,
        0.027,
        "B   Spherical predictions with anchor and rate sensitivity.     C   Same photons, corrected flux.     D   Trial phases share backgrounds.",
        fontsize=10.2,
        color=slate,
    )
    fig.savefig("chord.png")


def infrared():
    """Plot both the pre-specified test and the weaker carbon-line inference."""
    from matplotlib.lines import Line2D
    from scipy.ndimage import gaussian_filter1d

    import shadow

    ds = shadow.load()
    raw, skip, _, _, _ = shadow.scorecards(ds)
    fig = plt.figure(figsize=(14, 9.7), dpi=150)
    fig.text(
        0.058,
        0.954,
        "KELT-9 b   /   A shadow on a spinning star",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.058,
        0.911,
        "The planet blocks light from gas approaching us. A faster approach puts the crossing farther from the star’s center.",
        fontsize=13,
        color=slate,
    )
    grid = fig.add_gridspec(
        1, 3, left=0.071, right=0.918, bottom=0.535, top=0.817, wspace=0.13
    )
    tm = np.linspace(-2.1, 2.1, 200)
    leg = [
        Line2D([], [], color=ink, lw=1.8, ls=ls, label=name)
        for name, ls in [
            ("Outward forecast", "-"),
            ("2019 path", "--"),
            ("Reversed change", ":"),
        ]
    ]
    fig.legend(
        handles=leg,
        loc="upper center",
        bbox_to_anchor=(0.498, 0.898),
        ncol=3,
        fontsize=11,
    )
    titles = [
        "7 Sep 2025    ·    pilot",
        "3 Jul 2026    ·    withheld",
        "6 Jul 2026    ·    withheld",
    ]
    for j, d in enumerate(ds):
        ax = fig.add_subplot(grid[0, j])
        v = d["V"] + 18.0
        t = d["t"]
        z = d["profiles"].astype(float) * 1e6
        z -= gaussian_filter1d(z, 12.5, axis=1)
        z = gaussian_filter1d(z, 3.3, axis=1)
        ax.set_facecolor("#eceff1")
        im = ax.pcolormesh(
            v, t, z, cmap="RdBu_r", vmin=-1300, vmax=1300, shading="nearest"
        )
        for sign, line in zip((1, 0, -1), leg):
            vel, g = shadow.path(tm, float(d["yr"]), sign)
            hit = (g > 0.12) & (tm < t[-1] + 0.07)
            ax.plot(vel[hit], tm[hit], color=ink, lw=1.25, ls=line.get_linestyle())
        ax.set(
            xlim=(-77, 11),
            ylim=(-3.25, 2.27),
            yticks=range(-3, 3),
            xticks=[-70, -50, -30, -10, 10],
        )
        if j == 0:
            ax.set_ylabel("Hours from mid-transit")
        else:
            ax.tick_params(labelleft=False)
        ax.set_title(titles[j], fontsize=12, pad=8)
        if j == 1:
            ax.set_xlabel("Line velocity relative to the star   (km/s)")
    cb = fig.colorbar(
        im, cax=fig.add_axes([0.934, 0.535, 0.010, 0.282]), ticks=[-1000, 0, 1000]
    )
    cb.ax.tick_params(labelsize=9)
    cb.ax.set_title("ppm", fontsize=9)
    fig.text(
        0.07,
        0.458,
        "Red means less absorption than the night’s average. Blue means more. Gray marks missing coverage. Velocity smoothing is 6.6 km/s.",
        fontsize=10.5,
        color=slate,
    )
    ax = fig.add_axes([0.073, 0.153, 0.398, 0.222])
    ax.set_title("Which path matches the missing light?", fontsize=13, pad=12)
    ax.axhline(0, color=slate, lw=0.8)
    idx = (abs(np.arange(-195, 196)) >= 45) & (abs(np.arange(-195, 196)) <= 165)
    for j, (label, col, mark) in enumerate(
        [("Outward", teal, "o"), ("2019", rust, "s"), ("Reversed", blue, "^")]
    ):
        x = np.arange(3) + 0.2 * (j - 1)
        ax.errorbar(
            x,
            raw[:, j, 195],
            yerr=raw[:, j, idx].std(1),
            color=col,
            fmt=mark,
            capsize=3,
            ms=7,
            label=label,
        )
    ax.scatter(
        np.arange(3) - 0.2,
        skip[:, 0, 195],
        marker="x",
        c=ink,
        s=52,
        label="Outward, omit order 7",
        zorder=4,
    )
    ax.set(
        ylabel="Track projection  (ppm)",
        xticks=range(3),
        xticklabels=["Sep 7", "Jul 3", "Jul 6"],
        xlim=(-0.55, 2.55),
        ylim=(-1080, 1250),
    )
    ax.grid(axis="y", color=rule, lw=0.6)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.13),
        ncol=4,
        fontsize=8.7,
        columnspacing=0.9,
        handlelength=1.4,
    )
    ax = fig.add_axes([0.575, 0.153, 0.374, 0.222])
    ax.set_title("Where do four carbon lines put the shadow?", fontsize=13, pad=12)
    for j, d in enumerate(ds):
        a = shadow.carbon(d)
        jk, variants, _ = shadow.diagnostics(d)
        err = np.sqrt(3**2 + max(jk[0], np.max(abs(variants[:, 0] - a[0]))) ** 2)
        ax.errorbar(
            j,
            a[0],
            yerr=err,
            fmt="o",
            color=ink,
            ms=7,
            capsize=4,
            zorder=4,
            label="Measured" if not j else None,
        )
        for i, (label, col) in enumerate([("Outward", teal), ("2019", rust)]):
            value = -shadow.path(np.array([0.0]), d["yr"], 1 - i)[0][0]
            ax.plot(
                [j - 0.23, j + 0.23],
                [value] * 2,
                lw=2.2,
                color=col,
                ls="--" if i else "-",
                label=label if not j else None,
            )
    ax.set(
        xlim=(-0.55, 2.55),
        ylim=(20.0, 39.0),
        xticks=range(3),
        xticklabels=["Sep 7", "Jul 3", "Jul 6"],
        ylabel="Approach speed at mid-transit  (km/s)",
    )
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3, fontsize=9)
    ax.grid(axis="y", color=rule, lw=0.6)
    fig.text(
        0.068,
        0.036,
        "Left bars show scatter on displaced tracks. Right bars include the velocity zero point. The carbon fit reuses the same data and was added after inspection.",
        fontsize=10,
        color=slate,
    )
    fig.savefig("shadow.png")
    plt.close(fig)


if __name__ == "__main__":
    main()
    infrared()
