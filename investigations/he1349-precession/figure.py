"""Observer-facing comparison. Use measured profiles and preserve seasonal gaps."""

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.time import Time
from checks import split
from nods import arc, norm
from period import nights, profile

INK = "#142b43"
GREY = "#657788"
BLUE = "#1966a0"
RED = "#b1392e"
TEAL = "#007769"
GOLD = "#a66400"
PLUM = "#823d82"
PALE = "#dfe6ed"


def style(ax, title):
    ax.set_title(title, fontweight="bold", loc="left", pad=12, fontsize=13, color=INK)
    ax.grid(axis="y", c=PALE, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=3, color=GREY)
    for k, s in ax.spines.items():
        s.set_color("#acbbc9")
        if k in ("top", "right"):
            s.set_visible(False)


def calcium(h, nods):
    # Two nods share sky subtraction. Show at least the larger of their
    # half-difference and the inter-line standard error.
    profiles = []
    grid = np.arange(-720, 721, 60)
    for m, data in nods:
        if m["product"] != h["file"]:
            continue
        p, _, _ = arc(data[0])
        v, z = norm(np.polyval(p, np.arange(500, 1550) - 1000), data[1], h["bc"])
        profiles.append([[np.median(z[abs(u - i) < 30]) for i in grid] for u in v])
    assert len(profiles) == 2
    lines = np.mean(profiles, axis=0)
    uncertainty = np.maximum(
        lines.std(axis=0, ddof=1) / np.sqrt(3), np.ptp(np.mean(profiles, axis=1), axis=0) / 2
    )
    return grid, lines.mean(axis=0), uncertainty


def render(data, spectra, dest, nods):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.5,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.labelpad": 6,
            "savefig.facecolor": "white",
            "axes.unicode_minus": True,
            "legend.frameon": False,
        }
    )
    fig = plt.figure(figsize=(15, 11.45))
    gs = fig.add_gridspec(
        3,
        2,
        height_ratios=[1.18, 0.94, 0.73],
        hspace=0.55,
        wspace=0.20,
        left=0.078,
        right=0.976,
        top=0.833,
        bottom=0.083,
    )
    fig.text(
        0.078,
        0.959,
        "HE 1349−2305    /    SPECTROSCOPY OF PLANETARY DEBRIS",
        color=TEAL,
        fontsize=11,
        fontweight="bold",
    )
    fig.text(
        0.078,
        0.919,
        "HE 1349−2305    /    Two fixed periods miss the 2025 switch",
        fontsize=22,
        fontweight="bold",
    )
    fig.text(
        0.078,
        0.884,
        "The May and July spectra favor opposite sides. Smooth phase drift can fit the switch. The 464-day map remains viable on these four nights.",
        fontsize=11.5,
    )
    rows = data["measurements"]
    early, late = split(nights(rows))
    r = late[late.group == "reserve"]
    ax = fig.add_subplot(gs[0, 0])
    style(ax, "A    Calcium light shifted from red to blue")
    for (h, _), col, label in [
        (spectra[-4], RED, "2 May 2025"),
        (spectra[-1], BLUE, "16 July 2025"),
    ]:
        g, mu, s = calcium(h, nods)
        ax.errorbar(
            g, mu * 100, yerr=s * 100, lw=1.8, elinewidth=1, capsize=2, color=col, label=label
        )
    ax.axhline(0, color=GREY, lw=0.8)
    ax.axvline(0, color=GREY, lw=0.8, ls=":")
    ax.legend(loc="upper center", ncol=2, fontsize=10)
    ax.set(
        xlim=(-755, 755),
        ylim=(-5, 31),
        ylabel="Light above continuum (%)",
        xlabel="Velocity across the calcium lines (km/s)",
    )
    ax.text(0.035, 0.78, "Approaching", color=BLUE, transform=ax.transAxes, weight="bold")
    ax.text(0.965, 0.78, "Receding", color=RED, transform=ax.transAxes, ha="right", weight="bold")
    ax = fig.add_subplot(gs[0, 1])
    style(ax, "B    Four dates reserved for testing forecasts")
    x = r.mjd.to_numpy() - r.mjd.iloc[0]
    for k, col, ls, label in [
        ("502", PLUM, "--", "502 d"),
        ("459", GOLD, "--", "459 d"),
        ("464", BLUE, "-.", "464 d"),
        ("495", RED, "-.", "495 d"),
        ("modern", TEAL, "-", "2022–24 fit"),
        ("annual", GREY, ":", "One year"),
    ]:
        v = data["mask_check"]["symmetric"][k]
        b, s = np.array(v["mean"]), np.array(v["sigma"])
        ax.plot(x, b, ls, color=col, lw=1.9, label=label)
        ax.fill_between(x, b - s, b + s, color=col, alpha=0.10)
    ax.axhline(0, lw=0.8, color=GREY)
    ax.errorbar(
        x,
        r.value,
        yerr=data["mask_check"]["trend"]["symmetric"]["sigma"][-4:],
        fmt="o",
        ms=7,
        ecolor=INK,
        mec="white",
        capsize=4,
        color=INK,
        lw=1.8,
        zorder=5,
    )
    ax.scatter(
        x[1], r.value.iloc[1], s=70, marker="o", color="white", edgecolor=INK, zorder=6, lw=2
    )
    ax.set_xticks(x, ["2 May", "20 May", "28 Jun", "16 Jul"])
    ax.set(
        xlim=(-5, 80),
        ylim=(-326, 429),
        ylabel="Half-light velocity (km/s)",
        xlabel="2025  ·  X-shooter observations",
    )
    ax.legend(ncol=3, fontsize=8.8, loc="upper center", columnspacing=1.1)
    ax = fig.add_subplot(gs[1, :])
    style(ax, "C    How the balance of calcium light changed over 14 years")
    # Plot measurements only. No interpolated curve across unobserved years.
    ax.axhline(0, color=GREY, lw=0.7)
    ax.axvspan(2020.32, 2022.20, color="#f2f5f7")
    ax.text(
        2021.25, 95, "No spectra\nin this series", va="center", ha="center", fontsize=10, color=GREY
    )
    for z, label, col, m in [
        ("table", "2011–19 published", INK, "o"),
        ("bridge", "2020 FORS2", GOLD, "s"),
        ("new", "2022–24 X-shooter", TEAL, "o"),
        ("reserve", "2025 reserved", PLUM, "D"),
    ]:
        d = early if z in ("table", "bridge") else late
        d = d[d.group == z]
        x = Time(d.mjd.to_numpy(), format="mjd").decimalyear
        err = d.sigma.to_numpy()
        if z in ("new","reserve"):
            err = np.array(data["mask_check"]["trend"]["symmetric"]["sigma"][-18:])[late.group == z]
        ax.errorbar(
            x,
            d.value,
            yerr=np.sqrt(err**2 + 35**2 + 30**2),
            color=col,
            ms=5.5,
            fmt=m,
            capsize=2,
            elinewidth=1.1,
            label=label,
            mec="white",
            mew=0.6,
        )
    ax.set_xticks(np.arange(2011, 2027))
    ax.set(xlim=(2010.92, 2026.12), ylim=(-352, 459), ylabel="Half-light velocity (km/s)")
    ax.legend(ncol=4, fontsize=10, loc="upper center")
    ax = fig.add_subplot(gs[2, :])
    style(ax, "D    The best periods for a single repeating wave differ by about 100 days")
    grid = np.arange(200.0, 1000.1, 0.25)
    for group, col, label in [(early, INK, "2011–20"), (late, TEAL, "2022–25")]:
        cost = profile(group, grid)[0]
        ax.plot(grid, cost - cost.min(), color=col, lw=2, label=label)
    for p, lab, align, y in [
        (365.25, "Year", "right", 0.94),
        (459, "459 d", "right", 0.88),
        (502, "502 d", "left", 0.88),
    ]:
        ax.axvline(p, color=GREY, ls=":", lw=1)
        ax.text(
            p + (4 if align == "left" else -4),
            y,
            lab,
            color=GREY,
            ha=align,
            transform=ax.get_xaxis_transform(),
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.5),
        )
    ax.set(
        xlim=(200, 1000),
        ylim=(-9, 182),
        xlabel="Trial period (days)     ·     Lower is better",
        ylabel="Δχ² within each era",
    )
    ax.legend(loc="lower right", ncol=2, fontsize=10)
    fig.text(
        0.078,
        0.022,
        "A   Direct detector extraction. Bars include line and nod scatter.      B   Shading gives ±1 predictive SD. Open dot marks uncertain sign.",
        fontsize=10,
        color=GREY,
    )
    fig.text(
        0.078,
        0.005,
        "C   Bars include shared yearly scatter.      D   Each era has its own amplitude, phase and baseline. A near-year fit can be confused with observing seasons.",
        fontsize=10,
        color=GREY,
    )
    fig.savefig(
        dest, dpi=160, bbox_inches="tight", pad_inches=0.24, metadata={"Software": "matplotlib"}
    )
    plt.close(fig)
