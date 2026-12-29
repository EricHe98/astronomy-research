"""Rebuild the evidence figure from the offline measurements."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse

from verify import (
    TO_DD,
    B,
    P,
    basis,
    campaigns,
    combined,
    detail,
    known,
    month_check,
    predict,
    printed,
    profile,
    sensitivity,
    uncertainty,
    zfit,
    zsample,
)

INK = "#152c3f"
SLATE = "#486070"
TEAL = "#00796f"
RED = "#c3441c"
GOLD = "#a06705"
BLUE = "#3566a9"
GRAY = "#758998"
plt.rcParams.update(
    {
        "font.size": 10.5,
        "text.color": INK,
        "axes.edgecolor": "#b9c8cd",
        "axes.labelcolor": SLATE,
        "xtick.color": SLATE,
        "ytick.color": SLATE,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "legend.frameon": False,
        "legend.fontsize": 9.4,
        "axes.labelsize": 10.5,
        "font.family": "DejaVu Sans",
        "axes.unicode_minus": True,
    }
)


def year(d):
    return 2000 + (d - 51544.5) / 365.25


def title(ax, letter, heading, deck):
    ax.text(
        0,
        1.15,
        letter + "   " + heading,
        transform=ax.transAxes,
        weight="bold",
        size=13.2,
    )
    ax.text(0, 1.055, deck, transform=ax.transAxes, color=SLATE, size=9.8)
    ax.grid(axis="y", color="#dfe8eb", lw=0.7)
    ax.tick_params(length=3, labelsize=9.5)


def cartoon(fig):
    a = fig.add_axes([0.795, 0.876, 0.169, 0.11])
    a.set(xlim=(-0.1, 2.1), ylim=(-0.57, 0.57), aspect="equal")
    a.axis("off")
    a.add_patch(Ellipse((1, 0), 1.7, 0.67, fill=False, color=GRAY, lw=0.9, ls="--"))
    a.add_patch(Circle((0.15, 0), 0.13, facecolor="#8ccede", edgecolor=INK))
    a.add_patch(Circle((1.85, 0), 0.245, facecolor="#e4eff4", edgecolor=SLATE))
    x = np.linspace(0.28, 1.61)
    a.plot(x, -0.15 * np.sin((x - 0.26) * np.pi / 1.35), color=RED, lw=2)
    a.scatter([0.28], [0], c=RED, s=22, zorder=4)
    a.text(1, 0.075, "321.5 s", ha="center", weight="bold", size=11)
    a.text(
        1,
        -0.54,
        "Possible gas stream  ·  schematic",
        ha="center",
        size=8.5,
        color=SLATE,
    )


def traces(ax):
    title(
        ax,
        "A",
        "The X-ray pulse moved earlier",
        "NICER  ·  Same optical clock for both folds  ·  Photon errors",
    )
    phase = (np.arange(B) + 0.5) * P / B
    time = (phase - 95.33 + P / 2) % P - P / 2
    order = np.argsort(time)
    for lo, hi, label, c, m in [
        (59600, 59700, "April 2022", BLUE, "o"),
        (60630, 60670, "Nov–Dec 2024", RED, "s"),
    ]:
        v, e = profile(lo, hi)
        ax.errorbar(
            time[order],
            v[order],
            yerr=e[order],
            ms=3.1,
            marker=m,
            lw=1.3,
            elinewidth=0.7,
            color=c,
            label=label,
        )
    ax.set(
        xlim=(-161, 161),
        xlabel="Seconds from the early X-ray phase",
        ylabel="Count rate (per second)",
    )
    ax.legend(loc="upper right", borderaxespad=0.2, handlelength=1.4)
    ax.text(
        0.03,
        0.9,
        "≈11 s earlier",
        transform=ax.transAxes,
        color=RED,
        weight="bold",
        size=10,
    )
    ax.set_ylim(bottom=0)


def forecasts(ax, g):
    title(
        ax,
        "B",
        "No clock passed every test",
        "Four later campaigns  ·  Shading shows 1σ uncertainty of fitted clocks",
    )
    early = g[g.mjd < 59200]
    late = g[g.mjd >= 59200]
    dates = np.linspace(late.mjd.min(), late.mjd.max(), 160)
    forecasts = predict(early, dates)
    base = forecasts["opt3"][0][0]
    ax.errorbar(
        year(late.mjd),
        late.oc - base,
        np.hypot(late.err, uncertainty(early)),
        color=INK,
        marker="o",
        ms=6,
        linestyle="none",
        capsize=4,
        zorder=7,
    )
    for key, c, ls, s in [
        ("S3", RED, "-", "Published X-ray"),
        ("opt3", TEAL, "-", "Published optical"),
        ("S2", RED, "--", None),
        ("opt2", TEAL, "--", None),
    ]:
        val, cov = forecasts[key]
        y = val - base
        se = np.sqrt(cov.diagonal())
        ax.fill_between(year(dates), y - se, y + se, color=c, alpha=0.078, lw=0)
        ax.plot(year(dates), y, color=c, ls=ls, lw=2, label=s)
    ax.set(
        xlim=(2022.08, 2025.19),
        ylim=(-18.5, 25),
        ylabel="Delay vs. optical cubic (s)",
        xlabel="Year of reserved NICER observations",
    )
    ax.set_xticks(
        [2022.5, 2023, 2023.5, 2024, 2024.5, 2025],
        ["2022.5", "2023", "2023.5", "2024", "2024.5", "2025"],
    )
    ax.legend(loc="upper left", borderaxespad=0.2, handlelength=1.4)
    ax.text(
        0.02,
        0.055,
        "Solid  changing acceleration     Dashed  constant",
        transform=ax.transAxes,
        fontsize=9,
        color=SLATE,
    )


def trend(ax, g, pn):
    title(
        ax,
        "C",
        "How the pulse drifts over 24 years",
        "Observed minus calculated  ·  Separate clock zeros for five data sets",
    )
    a = combined(g, pn)
    (b, _c, r) = detail(a, 2)[1]
    beta, cov, _ = detail(a)[1]
    # Match each data series to NICER using its fitted relative cubic lag.
    shifts = b[2:] - beta[3:]
    r += pd.get_dummies(a.inst, dtype=float).to_numpy() @ (
        shifts - shifts[sorted(set(a.inst)).index("NICER")]
    )
    colors = {"ACIS": GOLD, "HRC": BLUE, "pn": "#9758ac", "NICER": RED, "optical": GRAY}
    for name, mark in [
        ("optical", "."),
        ("ACIS", "^"),
        ("HRC", "v"),
        ("pn", "D"),
        ("NICER", "o"),
    ]:
        m = a.inst == name
        ax.errorbar(
            year(a.mjd[m]),
            r[m],
            a.err[m],
            ls="none",
            ms=4.6,
            marker=mark,
            color=colors[name],
            alpha=0.6 if name == "optical" else 0.92,
            elinewidth=0.9,
            label={"optical": "Optical", "pn": "XMM"}.get(name, name),
        )
    t = np.linspace(a.mjd.min(), a.mjd.max(), 180)
    # Remove the projection onto the same lower-order ephemeris and instrument offsets.
    A = np.column_stack([basis(a.mjd, 2)[:, 1:], pd.get_dummies(a.inst, dtype=float)])
    wt = A.T / a.err.to_numpy() ** 2

    def remove(w, z):
        # Plot the phase evolution on the NICER zero. Instrument adjustments enter only as intercepts.
        proj = np.linalg.solve(wt @ A, wt @ w)
        return (
            z
            - basis(t, 2)[:, 1:] @ proj[:2]
            - proj[2 + sorted(set(a.inst)).index("NICER")]
        )

    out = remove(basis(a.mjd)[:, 3], basis(t)[:, 3])
    amp = beta[2] - known([55849 + 365.25], 2)[0]
    line = amp * out
    unc = abs(out) * max(np.sqrt(cov[2, 2]), sensitivity(a)[2] / abs(TO_DD))
    ax.fill_between(year(t), line - unc, line + unc, color=TEAL, alpha=0.15, lw=0)
    ax.axhline(0, color=SLATE, ls=":", lw=1)
    ax.plot(year(t), line, color=TEAL, lw=2)
    angle = lambda t: 2 * np.pi * (np.asarray(t) - 55849) / (365.25 * 100)
    wave = lambda t: np.sin(angle(t)) - angle(t)
    rival = detail(a, 2, wave(a.mjd))[1][0][-1] * remove(wave(a.mjd), wave(t))
    ax.plot(year(t), rival, color=INK, ls="--", lw=1.3)
    ax.legend(
        ncol=5, loc="upper center", handlelength=0.8, columnspacing=1, borderaxespad=0.2
    )
    ax.set(
        xlabel="Year",
        ylabel="Time relative to quadratic (s)",
        ylim=(-31, 28),
        xlim=(1999.2, 2026),
    )
    ax.text(
        0.13,
        0.04,
        "Cubic (green) and 100-year wobble (dashes) overlap",
        color=SLATE,
        transform=ax.transAxes,
        fontsize=9,
    )


def optical_check(ax):
    title(
        ax,
        "D",
        "Did visible light shift too?",
        "ZTF g and r  ·  Three time spans  ·  Night and month errors",
    )
    g = zsample()
    early = g[g.year <= 2021]
    groups = [early, g[g.year.between(2022, 2023)], g[g.year >= 2024]]
    zero = zfit(early)[2]

    def midpoint(q):
        w = (
            q.groupby("fid").flux.transform("median").to_numpy() / q.err.to_numpy()
        ) ** 2
        return np.average(q.bmjd, weights=w)

    start = midpoint(early)
    grid = np.linspace(g.bmjd.min(), g.bmjd.max(), 130)
    for k, color, ls, text in [
        ("S3", RED, "-", "X-ray cubic"),
        ("S2", RED, "--", "X-ray quadratic"),
        ("opt3", TEAL, "-", "Optical cubic"),
        ("opt2", TEAL, "--", "Optical quadratic"),
    ]:
        label = k[:-1]
        d = int(k[-1])
        pred = printed(grid, d, label) - printed(np.array([start]), d, label)[0]
        ax.plot(year(grid), pred, color=color, lw=1.7, ls=ls, label=text)
    for i, q in enumerate(groups):
        if len(q) < 20:
            continue
        _, _, val, err, _ = zfit(q)
        err = max(err, month_check(q)[1])
        u = year(q.bmjd.to_numpy())
        x = year(midpoint(q))
        ax.errorbar(
            x,
            val - zero,
            xerr=[[x - u.min()], [u.max() - x]],
            yerr=err,
            ls="none",
            color=INK,
            marker="o",
            ms=5.6,
            elinewidth=1.5,
            capsize=3,
            zorder=7,
        )
    ax.set(
        xlim=(2017.9, 2027.2),
        ylim=(-39, 49),
        xlabel="Year of ground observations",
        ylabel="Delay vs. early ZTF zero (s)",
    )
    ax.legend(ncol=2, loc="upper left", borderaxespad=0.35, handlelength=1.5)
    ax.text(
        0.025,
        0.04,
        "Fixed clocks aligned to 2018–21  ·  Horizontal bars span data",
        transform=ax.transAxes,
        color=SLATE,
        fontsize=8.8,
    )


def main():
    g = campaigns()
    pn = campaigns(pn=True)
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.45))
    fig.subplots_adjust(
        left=0.076, right=0.968, top=0.804, bottom=0.091, wspace=0.22, hspace=0.52
    )
    fig.text(
        0.076,
        0.935,
        "HM Cancri    /    Two white dwarfs racing around each other",
        weight="bold",
        fontsize=19,
    )
    fig.text(
        0.077,
        0.89,
        "In late 2024 the X-ray pulse arrived about 20 s early against one published clock. The cause is open.",
        size=12,
        color=SLATE,
    )
    cartoon(fig)
    traces(axes[0, 0])
    forecasts(axes[0, 1], g)
    trend(axes[1, 0], g, pn)
    optical_check(axes[1, 1])
    fig.savefig("pulse.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    main()
