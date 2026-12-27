"""Evidence for the retrospective follow-up, with the original search retained."""

from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt

import verify as v


def dates(t):
    return np.asarray(t) - 40587.0  # days relative to matplotlib's UTC origin


def render(dest):
    df, st = v.fit_visits()
    changes, maps = v.diffs(df, st)
    floors = v.scatter(df)[:, 3:].max(axis=1)
    blue = "#156489"
    orange = "#aa410c"
    grey = "#526372"
    ink = "#192d40"
    plt.rcParams.update(
        {
            "font.size": 10.5,
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#96a6ad",
            "legend.frameon": False,
            "axes.titleweight": "bold",
        }
    )
    fig = plt.figure(figsize=(13, 9.2), facecolor="white")
    grid = fig.add_gridspec(
        2,
        2,
        left=0.075,
        right=0.97,
        bottom=0.11,
        top=0.842,
        hspace=0.54,
        wspace=0.24,
        width_ratios=[1.22, 1],
    )
    fig.text(
        0.075,
        0.942,
        "A dusty star fades in visible light and brightens in the infrared",
        weight="bold",
        fontsize=19,
    )
    fig.text(
        0.075,
        0.902,
        "TYC 5360-1167-1    /    Two telescopes caught the fade. Neither infrared visit sampled the shaded interval.",
        fontsize=12,
        color=grey,
    )
    a = fig.add_subplot(grid[0, 0])
    _, n, _, _, _, s = v.asassn()
    n = n[n.t.between(58354, 58826)]
    g = v.gaia()
    g = g[g.t.between(58354, 58826)]
    a.axvspan(*dates([v.lo, v.hi]), color="#e7edf0")
    a.axhline(0, color=grey, lw=0.8)
    a.errorbar(
        dates(n.t),
        n.dm,
        yerr=s,
        ls="none",
        marker="o",
        mfc=blue,
        mec="white",
        mew=0.3,
        ms=4.4,
        ecolor="#84afbe",
        lw=0.7,
        label="ASAS-SN g",
    )
    a.errorbar(
        dates(g.t),
        g.g_mag,
        yerr=0.005,
        ls="none",
        marker="D",
        color=orange,
        ms=5,
        label="Gaia G",
    )
    for j, t in enumerate([58539.8, 58749.1]):
        a.axvline(
            dates(t), ls="--", lw=1.1, color=ink, label="WISE" if j == 0 else None
        )
    a.set(
        xlim=dates([58354, 58826]),
        ylim=(0.44, -0.08),
        ylabel="Fading from normal (mag)",
    )
    a.set_title("A    Ground and space observations agree", loc="left", pad=11)
    a.scatter(
        dates(n.t[n.dm > 0.44]),
        np.full(sum(n.dm > 0.44), 0.422),
        marker="v",
        s=31,
        c=blue,
    )
    a.text(
        0.018,
        0.07,
        f"{sum(n.dm > 0.44)} lows off scale ↓",
        transform=a.transAxes,
        fontsize=9,
        color=grey,
    )
    a.xaxis.set_major_locator(mdates.MonthLocator(interval=3))
    a.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    a.legend(loc="upper right", bbox_to_anchor=(1, -0.13), ncol=3, fontsize=9)
    b = fig.add_subplot(grid[0, 1])
    for i, band in enumerate((1, 2)):
        q = df[df.band == band]
        pct = (q.primary / q.primary.shift(2) - 1) * 100
        x = dates(q.t) + (i - 0.5) * 26
        b.errorbar(
            x,
            pct,
            yerr=100 * floors[i],
            marker=["o", "s"][i],
            ls="none",
            ms=4.5,
            elinewidth=0.95,
            capsize=1.7,
            color=[blue, orange][i],
            label=["3.4 µm", "4.6 µm"][i],
        )
    b.axhline(0, c=grey, lw=0.8)
    b.axvspan(*dates([58484, 58849]), color="#e7edf0", zorder=-2)
    b.set_title("B    Infrared light at the star", loc="left", pad=11)
    b.set(ylabel="Change from same season last year (%)", ylim=(-12.5, 16.5))
    b.xaxis.set_major_locator(mdates.YearLocator(2))
    b.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    b.legend(loc="upper left", ncol=2, fontsize=9)
    b.text(
        0.98,
        0.93,
        "2019 shaded",
        ha="right",
        transform=b.transAxes,
        fontsize=9,
        color=grey,
    )
    c = fig.add_subplot(grid[1, 0])
    rank = [r for r in v.compare() if r["originally_scored"]]
    x = np.arange(1, len(rank) + 1)
    y = np.array([1000 * r["weakest_mag"] for r in rank])
    c.scatter(x, y, s=11, color="#8aa6b3")
    c.set(
        xscale="log",
        yscale="symlog",
        ylim=(min(-50, 1.3 * y.min()), 600),
        xlabel="Rank among 951 stars with seasonal matches",
        ylabel="Weakest of four gains (mmag)",
    )
    c.set_yticks([-100, -10, 0, 10, 100], labels=["−100", "−10", "0", "10", "100"])
    c.axhline(0, c=grey, lw=0.7)
    for i, (txt, col) in enumerate(
        [("HD 166191    +286", ink), ("TYC 5360-1167-1    +69", orange)]
    ):
        c.scatter(i + 1, y[i], s=65, color=col, zorder=4)
        c.annotate(
            txt,
            (i + 1, y[i]),
            xytext=(10, -3),
            textcoords="offset points",
            color=col,
            weight="bold",
            fontsize=9.6,
        )
    c.set_title("C    Retrospective ranking", loc="left", pad=11)
    c.text(
        0.04,
        0.08,
        "Selected after seeing the data",
        transform=c.transAxes,
        fontsize=9,
        color=grey,
    )
    sub = grid[1, 1].subgridspec(1, 2, wspace=0.10)
    for j in range(2):
        p = fig.add_subplot(sub[0, j])
        idx = 2 + j
        k = np.flatnonzero(df.t.between(58530, 58760))[idx]
        # Show the weaker epoch. Same units and limits in both panels.
        img = maps[idx] / (df.iloc[k - 4].primary * st[k][1].max())
        p.imshow(
            100 * img,
            origin="lower",
            extent=(-14.4375, 14.4375, -14.4375, 14.4375),
            cmap="RdBu_r",
            vmin=-10,
            vmax=10,
            interpolation="bilinear",
        )
        p.scatter(0, 0, marker="o", s=155, facecolor="none", edgecolor="black", lw=1.2)
        p.scatter(-3.889, 5.113, marker="x", s=62, color="black", lw=1.6)
        p.text(
            0.045,
            0.905,
            ["3.4 µm", "4.6 µm"][j],
            transform=p.transAxes,
            fontsize=10,
            weight="bold",
        )
        p.plot([6, 11], [-11, -11], color=ink, lw=2)
        p.text(8.5, -9.8, "5″", ha="center", fontsize=9)
        p.set_xticks([])
        p.set_yticks([])
        if j == 0:
            p.set_title("D    September 2019 minus September 2018", loc="left", pad=12)
    fig.text(
        0.765,
        0.092,
        "○  target     ×  neighbour     E →     N ↑",
        ha="center",
        fontsize=10,
    )
    fig.text(
        0.765,
        0.06,
        "Blue −10%    /    white 0    /    red +10% of prior peak",
        ha="center",
        fontsize=9,
        color=grey,
    )
    fig.text(
        0.075,
        0.031,
        "A and B show empirical scatter. C uses symmetric log scaling. Seasonal changes in an existing disc can also account for the infrared light.",
        color=grey,
        fontsize=10,
    )
    fig.savefig(dest, dpi=170, metadata={"Software": "astronomy-research"})
    plt.close(fig)


if __name__ == "__main__":
    render(Path(__file__).with_name("figure.png"))
