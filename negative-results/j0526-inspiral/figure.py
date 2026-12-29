"""A single deciding graphic, rendered only from the two small evidence ledgers."""

import json

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from calibrate import center
from clocks import P0, phase
from early import F, arrays
from matplotlib.patches import Circle, Ellipse
from physics import delay

ink = "#142c40"
blue = "#096a94"
green = "#127760"
red = "#b6471a"
violet = "#694b96"
gray = "#596c7b"


def draw(data, sets, out, path):
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": ink,
            "axes.labelcolor": ink,
            "axes.edgecolor": "#aac1ce",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.color": gray,
            "ytick.color": gray,
            "axes.titleweight": "bold",
            "axes.titlesize": 13,
            "axes.titlepad": 13,
            "legend.frameon": False,
            "legend.fontsize": 9,
        }
    )
    fig = plt.figure(figsize=(13.5, 9.8))
    fig.subplots_adjust(top=0.815, bottom=0.104, left=0.076, right=0.974, hspace=0.52, wspace=0.24)
    fig.text(
        0.04,
        0.945,
        "J0526+5934   /   A 20.5-minute orbit seen over 15.6 years",
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.04,
        0.903,
        "The two brightness minima arrive progressively early. A changing light-travel time can mimic orbital decay.",
        fontsize=12,
    )
    fig.text(
        0.04,
        0.87,
        "Probable apparent acceleration   •   Physical cause inconclusive",
        color=green,
        fontsize=11,
        weight="bold",
    )
    diagram = fig.add_axes([0.827, 0.866, 0.15, 0.114])
    diagram.set_aspect("equal")
    diagram.axis("off")
    diagram.set(xlim=(-1.15, 0.82), ylim=(-0.55, 0.55))
    diagram.plot([-0.67, 0.33], [0, 0], color=gray, ls=":")
    diagram.add_patch(Ellipse((-0.67, 0), 0.56, 0.46, fc="#a0e0f5", ec=blue, lw=1.4))
    diagram.add_patch(Circle((0.33, 0), 0.047, facecolor="#fff5cf", edgecolor=red, lw=1.4))
    diagram.text(-0.16, -0.42, "Illustrative top view", ha="center", fontsize=8)
    diagram.text(-0.16, 0.33, "≈177,000 km apart", ha="center", fontsize=8)
    ax1, ax2, ax3, ax4 = [fig.add_subplot(2, 2, i) for i in range(1, 5)]
    for ax in (ax1, ax2, ax3, ax4):
        ax.grid(axis="y", color="#dde5ec", lw=0.65)
        ax.set_axisbelow(True)
    # The effective templates and the data have the same per-filter centering.
    # Bin each rival at the actual observation phases of the quadratic forecast.
    d = sets["original"]
    f = json.loads(F.read_text())
    signals = arrays(d, f)
    h = phase(d.t, f["quadratic"]["mu"]) % 1
    s = d.s.to_numpy()
    bands = d.filterID.to_numpy()
    y = center(d.y, s, bands)

    def bins(a):
        coords = []
        for j in range(10):
            m = np.floor(10 * h) == j
            if not m.any():
                continue
            w = s[m] ** -2
            yy = np.average(a[m], weights=w)
            res = np.bincount(
                np.unique(d.night.to_numpy()[m], return_inverse=True)[1], weights=w * (a[m] - yy)
            )
            se = np.linalg.norm(res) * np.sqrt(len(res) / max(1, len(res) - 1)) / w.sum()
            coords.append((np.average(h[m], weights=w), 100 * yy, 100 * max(w.sum() ** -0.5, se)))
        return np.array(coords).T

    x, ybin, e = bins(y)
    ax1.errorbar(x, ybin, e, fmt="o", color=ink, capsize=3, zorder=6, label="Pan-STARRS")
    for k, col, style, name in [
        ("quadratic", blue, "-", "Quadratic"),
        ("steady", red, "--", "Steady"),
        ("wobble", violet, ":", "15 yr delay"),
    ]:
        _, z, _ = bins(center(signals[k].mean(0), s, bands))
        ax1.plot(x, z, style, color=col, label=name, lw=2)
    ax1.set(
        xlabel="Orbital phase from the frozen Gaia + ZTF forecast",
        ylabel="Relative brightness (%)",
        xlim=(0, 1),
    )
    ax1.set_ylim(min(-8, min(ybin - e) - 0.5), max(11, max(ybin + e) + 3))
    ax1.set_title("A   |   Earlier light recovers the predicted wave", loc="left")
    ax1.legend(ncol=2, loc="upper left", columnspacing=1.2)
    ax2.set_title("B   |   Ground timing alone shows a bend", loc="left")
    ts = d.t.to_numpy()
    t = np.linspace(ts.min(), data["train"].query('clean and filtercode!="G"').t.max(), 400)
    yr = lambda u: 2000 + (u - 51544.5) / 365.25
    fits = out["fits"]
    for key, col, style, txt in [
        ("ground", blue, "-", "Quadratic"),
        ("steady", red, "--", "Steady (PS1 wave reversed)"),
        ("wobble", violet, ":", "15 yr delay"),
    ]:
        y, s = delay(t, fits[key], 15 if key == "wobble" else None)
        ax2.plot(yr(t), y, style, lw=2.2, color=col, label=txt)
        ax2.fill_between(yr(t), y - s, y + s, color=col, alpha=0.10)
    for early, mark, name in [(True, "o", "Pan-STARRS"), (False, "s", "ZTF")]:
        rows = [a for a in out["oc"] if (a["group"] < 100) == early]
        ax2.errorbar(
            [yr(a["t"]) for a in rows],
            [a["oc"] for a in rows],
            [a["err"] for a in rows],
            fmt=mark,
            ms=5,
            color=ink if early else green,
            capsize=3,
            label=name,
        )
    ax2.set(
        xlabel="Year   ·   grouped offsets from a fixed 1,230.37467 s clock",
        ylabel="Arrival residual (s)",
    )
    ax2.legend(loc="lower right", ncol=2, columnspacing=1.1)
    ax3.set_title("C   |   Spectra check the predicted crossings", loc="left")
    x = np.linspace(0, 1, 401)
    ax3.axhline(0, lw=0.8, color=gray)
    ax3.plot(
        x, 558.3 * np.sin(2 * np.pi * x), color=gray, lw=1.5, label="Ground phase, published K"
    )
    a = data["external"]
    for name, col, marker in [("GTC/OSIRIS", blue, "o"), ("Keck/LRIS", red, "s")]:
        g = a[a.source == name]
        fit = out["external"][name]
        p = phase(g.t, fits["ground"]["v"]) % 1
        # Recover instantaneous equivalents of the measured centroids for display.
        fac = np.sinc(g.dt.to_numpy() / P0)
        ax3.errorbar(
            p, (g.y - fit["fit"][0]) / fac, g.s / fac, fmt=marker, color=col, capsize=3, label=name
        )
    ax3.set(
        xlim=(0, 1),
        ylim=(-750, 880),
        xlabel="Orbital phase from Pan-STARRS + ZTF",
        ylabel="Relative radial velocity (km/s)",
    )
    ax3.legend(ncol=3, loc="upper left", columnspacing=1.3)
    ax4.set_title("D   |   Phase assumptions set the precision", loc="left")
    items = [
        ("ground", "Shared phase"),
        ("noZY", "Omit red z, y"),
        ("gr+aperture", "Aperture flux"),
        ("free", "Free survey phases"),
        ("splitFree", "Free in every filter"),
        ("apFree", "Aperture + free phases"),
        ("ztf", "ZTF only"),
    ]
    ax4.axvline(0, color=red, ls="--", lw=1)
    for j, (k, title) in enumerate(items[::-1]):
        a = fits[k]
        ax4.errorbar(
            a["v"][2],
            j,
            xerr=a["err"][2],
            fmt="o",
            color=blue if j == 6 else green,
            capsize=4,
            ms=5.5,
        )
        ax4.text(-17.3, j, title, va="center", fontsize=9)
    ax4.set(
        xlim=(-17.6, 1.3),
        ylim=(-0.6, 6.65),
        yticks=[],
        xticks=[-10, -8, -6, -4, -2, 0],
        xlabel="Apparent orbital period change (10⁻¹² s/s)",
    )
    ax4.spines["left"].set_visible(False)
    fig.text(
        0.04,
        0.028,
        "A   Unit-scale predictions at the same 46 epochs.   B–D   Retrospective checks. Shading and rate bars include season deletions.   C   Lin et al. velocities.",
        fontsize=9.5,
        color=gray,
    )
    fig.savefig(path, dpi=175, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    from verify import OUT, datasets, read

    a = read()
    draw(a, datasets(a), json.loads(OUT.read_text()), OUT.with_name("timing.png"))
