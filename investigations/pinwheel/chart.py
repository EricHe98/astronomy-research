"""The frozen test, competing spectral predictions and earlier Keck data."""

import matplotlib
import numpy as np

matplotlib.use("Agg")
import compare as c
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

INK = "#182e45"
BLUE = "#17699e"
RED = "#bb432b"
GREEN = "#087d71"
GOLD = "#925609"
GREY = "#536679"


def draw(path, z, q, r, pairs, f, n):
    plt.rcParams.update(
        {
            "font.size": 10.5,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": GREY,
            "ytick.color": GREY,
            "axes.edgecolor": "#98a9b7",
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.titleweight": "bold",
            "axes.titlecolor": INK,
            "legend.frameon": False,
            "font.family": "DejaVu Sans",
        }
    )
    fig, axs = plt.subplots(2, 2, figsize=(13.7, 9.8))
    fig.subplots_adjust(left=0.081, bottom=0.116, wspace=0.245, hspace=0.54, top=0.822, right=0.975)
    fig.text(
        0.042, 0.944, "Which light disappears when the Pinwheel fades?", size=21, weight="bold"
    )
    fig.text(
        0.043,
        0.904,
        "WR 104    /    Carbon loses contrast when the Pinwheel fades. Two forms of dilution can reproduce the dim spectra.",
        size=12,
        color=GREY,
    )

    def panel(ax, tag, title, subtitle):
        ax.text(-0.084, 1.155, tag, transform=ax.transAxes, weight="bold", size=12, color=GREEN)
        ax.text(-0.013, 1.155, title, transform=ax.transAxes, weight="bold", size=13)
        ax.text(-0.013, 1.065, subtitle, transform=ax.transAxes, color=GREY, size=10)
        ax.grid(axis="y", color="#dbe3e9", lw=0.75, zorder=-1)
        ax.set_axisbelow(True)

    a, b, e, h = axs.flat
    panel(
        a,
        "A",
        "Scan direction shifts the measured contrast",
        "30 groups of scans, 2014–19   •   line shows the early fit",
    )
    d = c.visits(z)[0]
    t = d[d.wr == 104].sort_values("t")
    scatter = t.groupby((t.t.diff() > 1).cumsum())[["rp", "g"]].std().fillna(0)
    resid = q.rp - np.polyval(np.polyfit(q.g, q.rp, 1), q.g)
    sy = 1.4826 * np.median(abs(resid - np.median(resid)))
    x = np.linspace(q.g.min(), q.g.max(), 120)
    train = q.cycle < 35
    y = np.polyval(np.polyfit(q.g[train], q.rp[train], 1), x)
    # Quantize rendered coordinates only, well below a pixel, so BLAS
    # rounding across platforms does not change the antialiasing.
    a.plot(x, np.round(100 * y, 8), color=INK, zorder=2, lw=1.7)
    a.axhline(q.rp[train].mean() * 100, color=GREY, linestyle="--", zorder=1, lw=1.5)
    for use, col, mk, label in [(q.offset < -7, BLUE, "o", "Offset < −7"),
                                 (q.offset > 0, RED, "D", "Offset > 0"),
                                 (~((q.offset < -7) | (q.offset > 0)), GREY, "s", "Other")]:
        a.errorbar(
            q.g[use],
            100 * q.rp[use],
            xerr=scatter.g[use],
            yerr=100 * np.maximum(sy, scatter.rp[use]),
            fmt="none",
            ecolor=col,
            alpha=0.37,
            lw=1,
        )
        a.scatter(
            q.g[use],
            100 * q.rp[use],
            s=37,
            marker=mk,
            c=col,
            edgecolors="white",
            lw=0.65,
            zorder=4,
            label=label,
        )
    a.set(
        xlabel="Gaia G magnitude   →   fainter",
        ylabel="971 nm blend contrast (%)",
        ylim=(-6, 26),
        xlim=(11.28, 13.78),
    )
    hh, ll = a.get_legend_handles_labels()
    a.legend(
        hh + [Line2D([0], [0], ls="--", color=GREY)],
        ll + ["Early mean"],
        ncol=3,
        loc="upper center",
        columnspacing=1,
        handletextpad=0.4,
        fontsize=9,
    )
    panel(
        b,
        "B",
        "Two dilution models fit the faint spectra",
        "Scan-matched groups 184 days apart   •   retrospective",
    )
    for i, row in pairs.iterrows():
        j = 1 - i
        b.plot(
            [100 * row.screen_lo, 100 * row.screen_hi],
            [j + 0.06] * 2,
            lw=8,
            color="#b6c6cd",
            solid_capstyle="butt",
        )
        b.scatter(
            row.fixed * 100,
            j + 0.06,
            marker="x",
            color=GOLD,
            s=75,
            lw=2,
            label="Steady line" if i == 0 else None,
        )
        b.errorbar(
            row.bright * 100,
            j + 0.19,
            xerr=100 * sy,
            marker="o",
            ms=6,
            mfc="white",
            mec=BLUE,
            mew=1.4,
            color=BLUE,
            capsize=2,
            label="Bright" if i == 0 else None,
        )
        b.errorbar(
            row.faint * 100,
            j - 0.12,
            xerr=100 * sy,
            marker="o",
            ms=6,
            color=RED,
            capsize=2,
            label="Dim" if i == 0 else None,
        )
        for val, dy, col, symbol, lab in [(row.dust, -0.26, GREEN, "^", "G + floor"),
                                            (row.binary, -0.35, BLUE, "s", "WC + OB fit")]:
            b.scatter(100*val, j + dy, color=col, marker=symbol, s=38, label=lab if i == 0 else None)
    b.set(
        xlabel="971 nm blend contrast (%)",
        yticks=[0, 1],
        yticklabels=["−135°", "−45°"],
        ylim=(-0.51, 1.90),
        xlim=(-1, 25),
    )
    b.xaxis.set_major_locator(MultipleLocator(5))
    hh, ll = b.get_legend_handles_labels()
    b.legend(
        hh + [Line2D([0], [0], lw=6, color="#b6c6cd")],
        ll + ["Screen"],
        loc="upper center",
        ncol=3,
        columnspacing=0.97,
        handletextpad=0.4,
        fontsize=9,
    )
    panel(
        e,
        "C",
        "A second carbon feature changed 13-fold",
        "Keck / LRIS   •   relative strength, 23 days apart   •   5 and 7 spectra",
    )
    x = (np.arange(161) - 80) * 0.64 + 5696
    for night, col, label in [("20030824", GREEN, "24 Aug 2003"), ("20030801", RED, "1 Aug 2003")]:
        ys = z["lris"][np.char.find(z["lris_key"], night) >= 0, 0, :].astype(float)
        u = np.arange(-80, 81)
        l = np.median(ys[:, (u >= -70) & (u <= -49)], axis=1)[:, None]
        j = np.median(ys[:, (u >= 49) & (u <= 70)], axis=1)[:, None]
        profiles = ys / ((l + j) / 2 + (j - l) * u / 119)
        e.fill_between(x, profiles.min(0), profiles.max(0), color=col, alpha=0.23)
        e.plot(x, np.median(profiles, 0), lw=2.2, color=col, label=label)
    e.set(
        xlim=(5650, 5742),
        ylim=(0.45, 8.5),
        xlabel="Approximate wavelength (Å)",
        ylabel="Flux / local continuum",
    )
    e.legend(loc="upper left", fontsize=9)
    # Slit profiles give an independent constraint on simple dilution.
    g = c.slit(f)
    e.text(0.69, 0.82, "1 Aug slit shift", ha="left", transform=e.transAxes, size=9, weight="bold")
    e.text(
        0.69,
        0.64,
        f"{g[0, 3]:.2f} pixel seen\n{c.dilution(z, f)[4, 2]:.2f} simulated¹",
        transform=e.transAxes,
        size=9,
        color=GREY,
    )
    panel(
        h,
        "D",
        "No reliable historical brightness law",
        "Keck and ASAS within 3 days   •   18 of 28 nights matched",
    )
    for band, col, marker, label in [
        ("LR", GREEN, "o", "5696 Å · 9 nights"),
        ("NS", BLUE, "s", "9711 Å · 9 nights / 8 groups"),
    ]:
        a1 = n[(n.band == band) & n.V.notna()]
        h.errorbar(
            a1.V,
            a1.ew,
            yerr=[a1.ew - a1.low, a1.high - a1.ew],
            color=col,
            fmt="none",
            lw=1.2,
            capsize=2,
        )
        h.scatter(
            a1.V,
            a1.ew,
            color=col,
            edgecolors="white",
            lw=0.6,
            s=49,
            marker=marker,
            label=label,
            zorder=3,
        )
    for date, caption, v0 in [("20030801", "1 Aug", 21), ("20030824", "24 Aug", 132)]:
        row = n[n.night == date].iloc[0]
        h.annotate(
            caption,
            xy=(row.V, row.ew),
            xytext=(13.78, v0),
            color=INK,
            fontsize=9,
            arrowprops=dict(arrowstyle="-", color=GREY),
        )
    h.set(
        xlabel="ASAS V magnitude   →   fainter",
        ylabel="Emission equivalent width (Å)",
        ylim=(0, 162),
        xlim=(12.51, 14.48),
    )
    h.legend(loc="upper left", ncol=2, fontsize=9, handletextpad=0.5)
    fig.text(
        0.043,
        0.048,
        "A–B  Bars show the empirical scatter, not formal errors. Gray segments in B span smooth extinction laws. D  Bars span exposures within a night.",
        size=9.5,
        color=GREY,
    )
    fig.text(
        0.043,
        0.021,
        "¹ If only the outer star diluted a fixed line. The August photometry was taken 2.7 and 1.9 days after the spectra. After Hill (2024), Williams (2014).",
        size=9.5,
        color=GREY,
    )
    fig.savefig(path, dpi=175, facecolor="white")
    plt.close(fig)
