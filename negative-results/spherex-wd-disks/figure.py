"""Draw the evidence directly from the replayed visit measurements."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from model import HOT, atmosphere, planck, single
from spectra import covariance, wise

INK = "#162f44"
RED = "#b74425"
TEAL = "#006f72"
GOLD = "#e39b42"
GREY = "#60768b"
PALE = "#ecf4f6"
CASES = ["2326+049", "2329+407", "0145+234", "J2100+2122", "J0510+2315"]
LABEL = ["G29−38", "WD 2329+407", "WD 0145+234", "J2100+2122", "J0510+2315"]


def panel(ax, title):
    ax.set_title(title, loc="left", pad=11, color=INK, weight="bold", fontsize=12)
    ax.grid(axis="y", color="#dfe8eb", lw=0.6)
    ax.set_axisbelow(True)


def spectrum(ax, obj, spectra, floor, windows):
    n = CASES[0]
    win = windows[(windows.wd == n) & (windows.gate == "ok")].iloc[0]
    g = spectra[n]
    _, star = atmosphere(n, obj["stars"][n], obj, g)
    p = g[g.v == win.v]
    w = p.wl.values
    t = p.wl.between(2, 3.5).values
    err = np.sqrt(covariance(p, floor).diagonal())
    # Conditional forecast uncertainty from the same noise model as Test A.
    wd = star(w)
    cov = covariance(p, floor) + np.outer(0.05 * wd, 0.05 * wd)
    xx = np.linspace(0.75, 5, 190)
    iv = np.linalg.inv(cov[t][:, t])
    yy = p.f.values[t] - wd[t]
    Q = planck(w[t], HOT[:, None])
    rng = np.random.default_rng(137)
    curves = []
    for y in rng.multivariate_normal(yy, cov[t][:, t], size=600):
        k, a, _, _ = single(y, iv, Q)
        curves.append((star(xx) + a * planck(xx, HOT[k])) / 1e3)
    low, high = np.percentile(curves, [16, 84], axis=0)
    model = star(xx) + win.amp * planck(xx, win["T"])
    ax.axvspan(4, 5, color="#faeade")
    ax.fill_between(xx, low, high, color=GOLD, alpha=0.33, lw=0)
    ax.plot(xx, star(xx) * 0.001, "--", color=GREY, label="White dwarf")
    ax.plot(
        xx,
        model * 0.001,
        color=RED,
        lw=2,
        label=f"1-T forecast   χ² = {win.short_chi:.1f} / {int(win.n_short) - 2} dof",
    )
    other = star(xx) + win.ah * planck(xx, win.hot)
    if win.ac:
        other += win.ac * planck(xx, win.cool)
    ax.plot(
        xx,
        other / 1000,
        ls=(0, (3, 2)),
        color=TEAL,
        lw=1.5,
        label="2-T fit   " + ("cool amplitude = 0" if win.ac == 0 else "both ranges"),
    )
    for sel, colour, marker in [(t | (w >= 4), INK, "o"), (~t & (w < 4), GREY, "o")]:
        ax.errorbar(
            w[sel],
            p.f.values[sel] / 1000,
            yerr=err[sel] / 1000,
            color=colour,
            fmt=marker,
            mfc=colour if colour == INK else "white",
            ms=3.4,
            lw=0.85,
        )
    ax.set(xlim=(0.7, 5.02), xlabel="Wavelength (µm)", ylabel="Flux density (mJy)")
    ax.set_ylim(0, 1.18 * ax.get_ylim()[1])
    ax.text(4.5, ax.get_ylim()[1] * 0.90, "Forecast\ntest", ha="center", color=RED, fontsize=9)
    ax.legend(frameon=False, loc="upper center", fontsize=8.4, bbox_to_anchor=(0.54, 1))
    panel(ax, "A    G29−38   /   first SPHEREx window")


def ranks_panel(ax, stars):
    panel(ax, "B    Does one dust temperature miss light at 4–5 µm?")
    t = stars[stars.group == "control"].sort_values("R")
    a = stars.loc[[n for n in CASES if n in stars.index]]
    ax.axvline(0, ls="--", lw=1.1, color=GREY)
    ax.axvline(100 * t.R.median(), color=TEAL, lw=1, alpha=0.65)
    y = np.linspace(0.3, 4.0, len(t))
    for i, (n, r) in enumerate(t.iterrows()):
        if n == "2207+121":
            continue
        ax.errorbar(
            r.R * 100, y[i], xerr=100 * r.err, fmt="o", ms=3.6, color=TEAL, ecolor="#89baba", lw=0.8
        )
    for i, (n, r) in enumerate(a.iterrows()):
        ax.errorbar(
            r.R * 100, 5 + i, xerr=100 * r.err, fmt="D", ms=5.2, color=RED, ecolor=RED, lw=1.1, capsize=2
        )
    ax.set_yticks(
        [2.15] + list(range(5, 5 + len(a))),
        [f"{len(t)} controls"] + [LABEL[CASES.index(n)] for n in a.index],
    )
    ax.set_xlabel("Measured minus predicted, as % of prediction")
    ax.set_ylim(0, 5 + len(a))
    ax.grid(False)
    ax.set_xlim(-64, 110)
    q = t.loc["2207+121"]
    assert q.R == t.R.max() and q.R > 1.10
    ax.annotate(
        f"WD 2207+121   +{100 * q.R:.0f} ± {100 * q.err:.0f}%",
        xy=(109, 4),
        xytext=(103, 4.35),
        ha="right",
        va="bottom",
        fontsize=8.5,
        color=TEAL,
        arrowprops={"arrowstyle": "-|>", "color": TEAL},
    )
    ax.text(
        0.98,
        0.96,
        "Single-window errors\nTeal line = control median",
        ha="right",
        va="top",
        transform=ax.transAxes,
        color=TEAL,
        fontsize=8.5,
    )


def timelines(fig, grid, obj, b):
    axes = grid.subgridspec(5, 1, hspace=0.22)
    for i, n in enumerate(CASES):
        ax = fig.add_subplot(axes[i])
        h = wise(obj["stars"][n])
        for k, col in [(1, TEAL), (2, RED)]:
            w = h.dropna(subset=[f"f{k}"])
            s = b[(b.wd == n) & (b.band == k)]
            scale = w[f"f{k}"].median()
            ax.errorbar(
                2000 + (w.mjd - 51544.5) / 365.25,
                w[f"f{k}"] / scale,
                yerr=w[f"e{k}"] / scale,
                marker="o",
                mfc="white",
                color=col,
                ls="none",
                lw=0.85,
                ms=3.6,
            )
            ax.errorbar(
                2000 + (s.mjd - 51544.5) / 365.25,
                s.flux / scale,
                yerr=s.err / scale,
                xerr=np.array([s.mjd - s.lo, s.hi - s.mjd]) / 365.25,
                color=col,
                marker="D",
                ls="none",
                lw=1.2,
                ms=3.8,
                capsize=2,
            )
        ax.axhline(1, ls=":", color=GREY, lw=0.8, zorder=-1)
        ax.axvspan(2025, 2027.1, color=PALE, zorder=-2)
        ax.set_xlim(2009.8, 2027.1)
        ax.set_xticks(np.arange(2010, 2027, 2))
        if i < 4:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("Calendar year")
        ax.set_ylabel(
            LABEL[i] + (" *" if i == 3 else ""),
            rotation=0,
            ha="right",
            va="center",
            labelpad=15,
            fontsize=9,
            color=INK,
        )
        if i == 0:
            panel(ax, "C    The five published inverse trends   /   flux divided by each WISE median")
        ax.set_yscale("log")
        ax.set_ylim(0.34, 4.3)
        ax.set_yticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"])
        ax.minorticks_off()
        ax.tick_params(axis="y", labelsize=8)
        if i == 0:
            handles = [
                Line2D([], [], color=col, lw=2, label=label)
                for col, label in [(TEAL, "3.4 µm"), (RED, "4.6 µm")]
            ]
            handles += [
                Line2D([], [], ls="", color=INK, marker=m, mfc=f, ms=5, label=l)
                for m, f, l in [("o", "white", "WISE"), ("D", INK, "SPHEREx synthesis")]
            ]
            ax.legend(
                handles=handles,
                ncol=4,
                frameon=False,
                loc="lower right",
                bbox_to_anchor=(1, 1.05),
                fontsize=8.8,
            )


def draw(file, result):
    obj, prepared, windows, stars, b, _c, _fits, _table = result
    _x, floor, _screen, _field, spectra, _hist, _syn, _quiet = prepared
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#b1c4cc",
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": GREY,
            "ytick.color": GREY,
        }
    )
    fig = plt.figure(figsize=(14, 11))
    grid = fig.add_gridspec(
        2,
        2,
        height_ratios=[0.93, 1.36],
        left=0.115,
        right=0.97,
        top=0.87,
        bottom=0.118,
        hspace=0.39,
        wspace=0.35,
    )
    fig.text(0.055, 0.954, "Dust around 52 white dwarfs", weight="bold", fontsize=21)
    fig.text(
        0.055,
        0.919,
        "Five disks reddened as they brightened. Do their later spectra show more cool dust?",
        fontsize=12,
        color=GREY,
    )
    spectrum(fig.add_subplot(grid[0, 0]), obj, spectra, floor, windows)
    ranks_panel(fig.add_subplot(grid[0, 1]), stars)
    timelines(fig, grid[1, :], obj, b)
    fig.text(
        0.055,
        0.05,
        "A   Open circles are outside the dust fits (<2 and 3.5–4 µm). The 2-T fit includes the shaded range. Before re-extraction the 1-T χ² was 58.4 / 11 dof.",
        fontsize=9,
        color=GREY,
    )
    fig.text(
        0.055,
        0.025,
        "C   Diamonds span weeks. Horizontal bars cover each band’s contributing exposures and can be smaller than the symbol.   * J2100 has a bright neighbour.",
        fontsize=9,
        color=GREY,
    )
    fig.savefig(file, dpi=175, facecolor="white")
    plt.close(fig)
