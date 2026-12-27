from forecast import HERE, swing
import json
import numpy as np
import matplotlib.pyplot as plt


def plot(x):
    out = json.loads((HERE / "checks.json").read_text())
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(11, 4.5), width_ratios=[1.22, 1], layout="constrained"
    )
    blue = "#14648a"
    orange = "#bd512a"
    dark = "#203046"
    k = out["all"][0]
    u = k["coeff"]
    ph = np.linspace(0, 1, 400)
    a.plot(
        ph, u[2] * np.sin(ph * 2 * np.pi) + u[3] * np.cos(ph * 2 * np.pi), color=dark
    )
    for s, i, label, c, m in [
        ("S", 1, "Sloan 2021–24", blue, "o"),
        ("D", 4, "DESI", orange, "s"),
        ("B", 5, "BOSS 2014", "#167760", "D"),
    ]:
        t = x[x.site == s]
        a.errorbar(
            ((t.time - 59933) * 1440 / u[0]) % 1,
            t.v - u[1] - (u[i] if i != 1 else 0),
            np.hypot(t.err, 15.62),
            fmt=m,
            color=c,
            markersize=4,
            elinewidth=0.65,
            label=label,
            alpha=0.86,
        )
    a.set(
        xlabel=f"Phase on the {k['P']/60:.2f} h joint fit",
        ylabel="Velocity relative to fitted offset (km/s)",
        xlim=(-0.03, 1.03),
    )
    a.legend(loc="lower left", ncol=3, fontsize=8, frameon=False)
    a.set_ylim(-350, 210)
    a.set_title("A   Motion along our line of sight", loc="left", weight="bold")
    for j, s in enumerate(["B", "D"]):
        v, e = swing(x[x.site == s])
        b.errorbar(
            j - 0.285,
            v,
            e,
            color=dark,
            fmt="o",
            capsize=4,
            label="Observed" if not j else None,
        )
        for i, (c, minutes) in enumerate([(blue, 2791), (orange, 2958), ("#77589c", 948)]):
            r = min(out["Sloan"], key=lambda row: abs(row["P"] - minutes))
            assert abs(r["P"] - minutes) < 2
            p = f"{r['P']/60:.2f} h"
            _, lo, mid, hi = r[s]
            b.errorbar(
                j - 0.095 + 0.19 * i,
                mid,
                yerr=[[mid - lo], [hi - mid]],
                fmt="s",
                capsize=4,
                color=c,
                label=p if not j else None,
            )
    b.axhline(0, color="0.65", lw=0.8)
    b.set(
        xticks=[0, 1],
        xticklabels=["BOSS • 1 day apart", "DESI • 36 days apart"],
        ylabel="Second velocity minus first (km/s)",
        xlim=(-0.46, 1.46),
        ylim=(-255, 275),
    )
    b.legend(frameon=False, fontsize=8, ncol=4, loc="upper center", title="Sloan-only forecasts vs measured changes", title_fontsize=9, columnspacing=0.7, handletextpad=0.3)
    b.set_title("B   Which way did the velocity change?", loc="left", weight="bold")
    for ax in [a, b]:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.12)
    fig.suptitle(
        "J0852+5142   /   Two nights a decade ago test the orbit",
        size=15,
        weight="bold",
        color=dark,
    )
    fig.savefig(HERE / "motion.png", dpi=170)
