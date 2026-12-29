"""Redraw the physical comparison from the compact ledgers, offline."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from verify import field_test, local
import numpy as np
import pandas as pd
from orbit import CUT, K26, ROOT, YR, designs, fit, load, plate, visits
from dynamics import images, orbit_fit, integrate, HG_PM
from velocity import nights, nss, rvtest, nss_rv, vr

ink = "#172e43"
teal = "#006f72"
gold = "#be620d"
blue = "#486795"
pale = "#dbe4eb"
mid = "#5c7080"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.labelcolor": ink,
        "text.color": ink,
        "axes.edgecolor": "#b6c4ce",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": mid,
        "ytick.color": mid,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "axes.titlesize": 12.3,
        "axes.titlepad": 12,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
    }
)


def sky(ax, p):
    ax.set_title("A    Two companions seen from Chile")
    ax.set_aspect("equal")
    pic = images()
    for name, col, k in [("B", gold, 0), ("c", teal, 3)]:
        q = pic[pic.body == name]
        t = np.linspace(min(q.mjd), max(q.mjd), 150)
        a = integrate(p, t)[:, k : k + 2, 0] * p[-1]
        ax.plot(*a.T, color=col, lw=2)
        ax.scatter(
            q.east, q.north, edgecolors="white", linewidths=0.8, s=40, c=col, zorder=5
        )
        ax.annotate(
            "",
            xy=a[82],
            xytext=a[64],
            arrowprops=dict(arrowstyle="-|>", color=col, mutation_scale=15, lw=1.8),
        )
    ax.scatter(0, 0, marker="*", s=170, c=ink)
    ax.text(-14, 0, "Star", va="center", weight="bold")
    ax.text(146, 160, "2019", color=gold)
    ax.text(-115, 88, "2025", color=gold)
    ax.text(143, 111, "B    Brown dwarf", color=gold, weight="bold")
    ax.text(151, -54, "c    Giant planet", color=teal, weight="bold")
    ax.text(148, -80, "2021–22", color=teal)
    ax.plot([149, 149 - 4 * p[-1]], [-126, -126], color=ink, lw=2)
    ax.text(149, -115, "4 au", fontsize=9)
    ax.set(
        xlim=(186, -208),
        ylim=(-144, 240),
        xlabel="East offset (mas)   ·   east is left",
        ylabel="North offset (mas)",
    )
    ax.set_xticks([150, 75, 0, -75, -150])
    ax.grid(color=pale, lw=0.55, zorder=-3)
    ax.set_axisbelow(True)


def scans(ax, d):
    ax.set_title("B    The predicted tug in 30 later Gaia scans")
    x = plate(d)
    j = d.mjd.to_numpy() < CUT

    def late(v):
        return v[~j] - x[~j] @ fit(x[j], v[j])

    b, c = designs(d).T
    xp = late(b + c)
    y = late(d.al.to_numpy())
    s = 0.1 * np.sqrt(1 + (x[~j] @ np.linalg.inv(x[j].T @ x[j]) * x[~j]).sum(axis=1))
    ax.axhline(0, lw=0.9, color=pale)
    ax.plot([-3.15, 2.7], [-3.15, 2.7], color=teal, lw=2, label="Both companions")
    ax.scatter(xp, late(b), color=gold, marker="^", s=23, label="B alone")
    ax.scatter(
        xp,
        late(nss(d)),
        color=blue,
        marker="x",
        s=38,
        lw=1.5,
        label="One orbit (fit to all scans)",
        zorder=4,
    )
    ax.errorbar(
        xp,
        y,
        s,
        fmt="o",
        mfc="white",
        mec=ink,
        ecolor=ink,
        lw=0.95,
        ms=4.7,
        label="Gaia",
        zorder=3,
    )
    ax.set(
        xlim=(-3.32, 2.86),
        ylim=(-3.25, 2.97),
        xlabel="Predicted shift from the pair (mas)",
        ylabel="Shift along each scan (mas)",
    )
    ax.legend(loc="upper left", ncol=1)
    ax.text(
        0.97,
        0.06,
        "Prediction error, RMS\n"
        + f"Pair   {np.mean((y-xp)**2)**.5:.2f} mas\nB alone   {np.mean((y-late(b))**2)**.5:.2f} mas",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=9,
        color=ink,
    )


def speeds(ax, n):
    ax.set_title("C    How fast the star receded from us")
    a, _ = rvtest(n)
    t = n.mjd.to_numpy()
    yr = lambda t: 2000 + (t - 51544.5) / YR
    ax.axvspan(2020, 2023.05, color="#f0f5f8", zorder=-5)
    ax.text(2021.52, -178, "Later nights", ha="center", color=mid, fontsize=9)
    tt = np.linspace(t.min(), t.max(), 450)

    def models(t):
        b, c = vr(t, K26).T
        return [b + c, b, nss_rv(t)]

    for (name, label, col, ls), vel, orig in zip(
        [
            ("Kral", "Both", teal, "-"),
            ("B only", "B alone", gold, "-."),
            ("Gaia +", "One orbit", blue, "--"),
        ],
        models(tt),
        models(t),
    ):
        ax.plot(
            yr(tt),
            vel + a[name].iloc[0] - orig[0],
            color=col,
            ls=ls,
            lw=1.9,
            label=label,
        )
    s = n.error.to_numpy()
    valid = s < 300
    ax.errorbar(
        yr(t[valid]),
        n.speed.to_numpy()[valid],
        s[valid],
        fmt="o",
        ms=4.2,
        mfc="white",
        mec=ink,
        ecolor=ink,
        lw=0.75,
        zorder=4,
    )
    assert np.sum(~valid) == 1
    xx = yr(t[~valid])[0]
    ax.annotate(
        f"Twilight   {n.speed.to_numpy()[~valid][0]:.0f} ± {s[~valid][0]:.0f}",
        xy=(xx, 266),
        xytext=(xx, 193),
        ha="center",
        fontsize=8.6,
        arrowprops=dict(arrowstyle="->", color=mid),
    )
    ax.set(
        xlim=(2016.35, 2023.05),
        ylim=(-210, 277),
        xlabel="Year",
        ylabel="Relative velocity (m/s)   ·   redward positive",
    )
    ax.legend(
        ncol=3, loc="upper center", bbox_to_anchor=(0.52, -0.16), handlelength=2.1
    )
    ax.set_xticks(range(2017, 2024))


def masses(ax, p, r, pr, rr, pa, ra):
    ax.set_title("D    How heavy is planet c?")
    rows = [
        ("Hinkley et al. (2023)", 12.7, 1.0, 1.2),
        ("Kral et al. (2026)", 11.1, 0.5, 0.4),
    ]
    for name, q, z in [
        ("Gaia + images", p, r),
        ("+ velocities", pr, rr),
        ("+ long baseline too", pa, ra),
    ]:
        e = local(z)[14]
        rows.append((name, q[14], e, e))
    ax.axhline(2.5, color=pale, lw=1.1)
    for j, (label, m, lo, hi) in enumerate(rows):
        col = mid if j < 2 else teal
        ax.errorbar(
            [m], [4 - j], xerr=[[lo], [hi]], fmt="o", color=col, lw=2, ms=6, capsize=4
        )
        ax.text(
            m + hi + 0.21,
            4 - j,
            f"{m:.1f}",
            ha="left",
            va="center",
            weight="bold",
            color=col,
        )
    ax.set(
        xlim=(6.5, 15),
        ylim=(-0.8, 4.65),
        yticks=np.arange(4, -1, -1),
        yticklabels=[r[0] for r in rows],
        xlabel="Mass of c (Jupiters)",
    )
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=pale, lw=0.6)
    ax.text(
        0.5,
        -0.224,
        "Local errors only. Omitting an imaging year shifts\nthe sky-only estimate to 7.2–10.9 Jupiters.",
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=9,
        color=mid,
    )


def main():
    d = visits(load("star"))
    n = nights(pd.read_csv(ROOT / "harps.csv"))
    n["error"] = np.maximum(43.0, n.scatter)
    q = field_test(
        load("controls"),
        pd.read_csv(ROOT / "baseline.csv", dtype={"source_id": str}).set_index(
            "source_id"
        ),
    )
    p, r = orbit_fit(d)
    pr, rr = orbit_fit(d, start=p, rv=n)
    pa, ra = orbit_fit(
        d, start=pr, rv=n, baseline=(HG_PM + np.median(q[:, 1:3], axis=0), 0.08)
    )
    fig = plt.figure(figsize=(13.0, 10.2))
    fig.text(
        0.07,
        0.949,
        "HD 206893   /   When two companions look like one",
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.07,
        0.909,
        "The six-year planet and the thirty-year brown dwarf pull on the same star. For a few years their combined pull mimics a single orbit.",
        fontsize=11,
        color=mid,
    )
    sky(fig.add_axes([0.058, 0.548, 0.38, 0.302]), p)
    scans(fig.add_axes([0.585, 0.548, 0.368, 0.302]), d)
    speeds(fig.add_axes([0.075, 0.137, 0.385, 0.297]), n)
    masses(fig.add_axes([0.625, 0.137, 0.329, 0.297]), p, r, pr, rr, pa, ra)
    fig.text(
        0.07,
        0.022,
        "VLTI / GRAVITY  ·  ESA / Gaia DR4  ·  ESO / HARPS  ·  Hipparcos–Gaia     |     mas = milliarcsecond     ·     1 au = Earth–Sun distance",
        fontsize=9.4,
        color=mid,
    )
    fig.savefig(ROOT / "motion.png", dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
