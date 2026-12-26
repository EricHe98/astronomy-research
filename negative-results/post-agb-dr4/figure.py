"""All symbols come from the replay, including the competing RV trend."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

from compare import kepler
from motion import velocities

INK = "#142f45"
MUTED = "#496275"
BLUE = "#006a88"
RUST = "#b64a21"
GOLD = "#f0bc66"
GRID = "#d5e1e4"


def draw(t, data, info, dest):
    plt.rcParams.update(
        {
            "font.size": 10,
            "font.family": "DejaVu Sans",
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.labelcolor": INK,
            "text.color": INK,
            "axes.edgecolor": GRID,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "legend.frameon": False,
            "axes.titleweight": "bold",
        }
    )
    fig = plt.figure(figsize=(13.6, 9.3), facecolor="white")
    fig.text(
        0.055,
        0.947,
        "Do dusty discs betray hidden companions?",
        fontsize=23,
        weight="bold",
    )
    fig.text(
        0.055,
        0.903,
        "69 evolved stars   /   The six disc stars with a Gaia orbit already had a published period. The matched comparisons are inconclusive.",
        fontsize=11.5,
        color=MUTED,
    )

    def ax(x, y, title, sub):
        a = fig.add_axes([x, y, 0.395, 0.253])
        a.text(0, 1.21, title, transform=a.transAxes, fontsize=13, weight="bold")
        a.text(0, 1.095, sub, transform=a.transAxes, fontsize=9.7, color=MUTED)
        return a

    a = ax(
        0.083,
        0.535,
        "A   •   Extra Gaia flags among disc stars",
        "Disc minus matched control. Bars show 95% paired bootstrap ranges.",
    )
    a.axvline(0, color=MUTED, linestyle="--", lw=1.2)
    a.grid(axis="x", color=GRID, lw=0.6)
    a.set_axisbelow(True)
    a.set(
        yticks=[3, 2, 1, 0],
        yticklabels=["Shell", "Stellar", "Shell", "Stellar"],
        xlim=(-36, 67),
        ylim=(-0.55, 3.65),
        xlabel="Difference in percentage points      →  more disc stars flagged",
    )
    for k, y, color, marker in [("base", 3, BLUE, "o"), ("balanced", 1, RUST, "s")]:
        for i, m in enumerate(info["contrasts"][k]):
            lo, hi = np.array(m["paired_bootstrap_95"]) * 100
            z = m["rd"] * 100
            a.errorbar(
                z,
                y - i,
                xerr=[[z - lo], [hi - z]],
                fmt=marker,
                color=color,
                capsize=4,
                ms=7,
                lw=2,
            )
            a.text(
                65,
                y - i,
                f"{m['disc']} vs {m['control']}  /  {m['n']}",
                ha="right",
                va="center",
                fontsize=9,
                color=color,
                weight="bold",
            )
    a.axhline(1.5, color=GRID, lw=1)
    a.text(-34, 3.38, "Frozen", color=BLUE, fontsize=9, weight="bold")
    a.text(-34, 1.23, "Tighter balance", color=RUST, fontsize=9, weight="bold")
    a.set_xticks([-30, -15, 0, 15, 30, 45, 60])
    b = ax(
        0.563,
        0.535,
        "B   •   Three short orbits strain the size test",
        "Stellar radii and generous circular Roche lobes¹ on a common scale.",
    )
    b.set_xlim(0, 560)
    b.set_ylim(-48, 197)
    b.set_aspect("equal", adjustable="box")
    b.axis("off")
    for x, n, name in [
        (115, "P027", "V729 Ara"),
        (311, "P039", "HD 53300"),
        (474, "P152", "V760 Sgr"),
    ]:
        z = next(u for u in info["orbits"] if u["wd"] == n and u["mf"] is not None)
        for radius, face, edge in [
            (z["R"], GOLD, "#ba8125"),
            (z["circular_max"], BLUE, INK),
        ]:
            b.add_patch(Circle((x, 88), radius, facecolor=face, edgecolor=edge, lw=1))
        b.text(
            x,
            -28,
            name + "  ·  " + format(z["P"], ".2f") + " d",
            ha="center",
            fontsize=9.3,
            weight="bold",
        )
        b.text(
            x,
            -46,
            f"{z['R']:.0f} vs {z['circular_max']:.0f} solar radii",
            ha="center",
            fontsize=9.2,
            color=MUTED,
        )
    b.text(300, 177, "●  Star", color="#905513", weight="bold")
    b.text(392, 177, "●  Space available", color=BLUE, weight="bold")
    c = ax(
        0.083,
        0.12,
        "C   •   V534 Lyr needs another cycle of data",
        "Gaia velocities with formal errors. A straight drift fits better.",
    )
    row = next(q for q in info["orbits"] if q["wd"] == "P053")
    star = data["stars"]["P053"]
    orb = next(
        q
        for q in data["nss"]["nss_two_body_orbit"]
        if q["source_id"] == star["cat"]["source_id"]
    )
    days, v, e = velocities(star["vel"])
    x = np.linspace(min(days), max(days), 500)

    def model(u):
        return (
            np.sign(row["K_fit"])
            * row["K_photo"]
            * kepler(u, orb, star["cat"]["ref_epoch"])
        )

    c.errorbar(
        2010 + days / 365.25, v, yerr=e, fmt="o", ms=4, color=INK, capsize=1.7, zorder=4
    )
    c.plot(
        2010 + x / 365.25,
        model(x) + np.mean(v - model(days)),
        color=BLUE,
        lw=2,
        label="1,767-day orbit",
    )
    c.plot(
        2010 + x / 365.25,
        np.polyval(np.polyfit(days, v, 1), x),
        color=RUST,
        lw=2,
        ls="--",
        label="Linear drift",
    )
    c.set(xlabel="Year (TCB)", ylabel="Radial velocity (km/s)", ylim=(-161, -89))
    c.grid(axis="y", color=GRID, lw=0.6)
    c.legend(loc="upper left", fontsize=9)
    q = ax(
        0.563,
        0.12,
        "D   •   No disc passed the infrared screen",
        "Each tile is one star. Brighter W1 first within each row, missing W1 last.",
    )
    q.set(
        xlim=(-0.8, 32.2),
        ylim=(-0.75, 2.63),
        yticks=[2, 1, 0],
        yticklabels=["Disc", "Shell", "Stellar"],
        xticks=[],
    )
    q.spines[["bottom", "left"]].set_visible(False)
    q.tick_params(length=0)
    colors = [BLUE, RUST, INK]
    for y, label in [(2, "disc"), (1, "shell"), (0, "stellar")]:
        g = t[t.sed == label].sort_values("W1")
        for j, u in enumerate(g.itertuples()):
            k = 2 if u.bloom else 1 if u.core else 0
            q.scatter(
                j,
                y,
                marker=["o", "s", "s"][k],
                s=81,
                edgecolor=colors[k],
                facecolor=colors[k] if k else "white",
            )
        q.text(
            len(g) + 0.15,
            y,
            f"{sum(g.core > 0)}/{len(g)}",
            va="center",
            weight="bold",
            fontsize=9,
        )
    q.legend(
        handles=[
            Line2D(
                [], [], marker=k, color=z, markerfacecolor=f, ls="", label=label, ms=8
            )
            for k, z, f, label in [
                ("s", INK, INK, "Bloom"),
                ("s", RUST, RUST, "Overflow only"),
                ("o", BLUE, "white", "No core flag"),
            ]
        ],
        loc="lower left",
        bbox_to_anchor=(-0.025, -0.24),
        ncol=3,
        fontsize=9.3,
        handletextpad=0.25,
    )
    fig.text(
        0.056,
        0.021,
        "¹ Generous Roche-lobe bound for a 0.9 solar-mass primary. Stellar sizes depend on luminosity and temperature. Infrared screening stopped after a veto.",
        fontsize=9.4,
        color=MUTED,
    )
    fig.savefig(dest, dpi=190, metadata={"Software": "astronomy-research"})
    plt.close(fig)
