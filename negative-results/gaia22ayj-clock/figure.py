"""One evidence figure, using the portable archive only."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from model import BASE, basis, clock
from pulses import FORECAST, stats
from spectral import compare, design, pairs, prepare, stats_spx
from transfer import optical, transfer

INK, SUB, GRID = "#152a43", "#435771", "#dde4ec"
TEAL, PLUM, GOLD = "#00786b", "#6641a5", "#b45115"


def draw(data, dest):
    from verify import wise

    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.edgecolor": "#aab8c5",
            "xtick.color": SUB,
            "ytick.color": SUB,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.family": "DejaVu Sans",
            "axes.titleweight": "bold",
            "axes.titlesize": 12,
            "legend.frameon": False,
        }
    )
    z = data["ztf"]
    c = optical(z[~z.event])[0]
    a = prepare(data["spx"])
    q = pairs(a, 1)
    x, rate = FORECAST["grid"]["reported"][0][:2]
    contrast = compare(q, c)
    amp = contrast["alpha"]
    rms = np.linalg.norm(c) / np.sqrt(2)
    fig = plt.figure(figsize=(13.8, 9.1), facecolor="white")
    fig.text(
        0.065,
        0.951,
        "Gaia22ayj   /   A stronger pulse in the shorter infrared band",
        fontsize=20,
        weight="bold",
    )
    fig.text(
        0.065,
        0.912,
        "Suggestive color difference in simultaneous SPHEREx exposures"
        "    •    The longer-wave pulse alone remains suggestive",
        color=SUB,
        fontsize=12,
    )
    ax = fig.add_axes([0.074, 0.563, 0.424, 0.26])
    ax.set_title("A    The same instant, two infrared colors", loc="left", pad=14)
    ax.axhline(0, color=SUB, ls="--", lw=1.5, label="Equal pulses")
    phase = clock(q.t.to_numpy(), x, rate) % 1
    y = q.flux.to_numpy().copy()
    T = design(q, "reported") @ c
    e = q.sigma.to_numpy()
    use = np.ones(len(q), bool)
    for _, u in q.groupby("window"):
        j = u.index
        if len(j) < 3:
            use[j] = False
            continue
        M = np.c_[np.ones(len(j)), u.wl - u.wl.mean()]
        # Partial residuals: remove only the simultaneously fitted continuum.
        y[j] -= M @ np.linalg.lstsq(M / e[j, None], (y[j] - amp * T[j]) / e[j], rcond=None)[0]
    ax.errorbar(
        phase[use],
        y[use],
        e[use] * contrast["resid_scale"],
        fmt="o",
        ms=3.7,
        lw=0.7,
        alpha=0.66,
        color=TEAL,
        ecolor="#64aaa4",
        label="Paired exposures",
    )
    phi = np.linspace(0, 1, 400)
    ax.plot(
        phi,
        amp * (basis(phi, np.median(q.dt), BASE, sur=True)[:, 1:] @ c),
        color=INK,
        lw=2.2,
        label="Optical shape fitted to difference",
    )
    ax.set_xlim(0, 1)
    ax.set_xlabel("Phase of the 561.52 s optical clock")
    ax.set_ylabel("Short − long pulse (µJy)")
    ax.legend(
        ncol=3,
        loc="upper left",
        bbox_to_anchor=(-0.02, -0.245),
        fontsize=8.6,
        handlelength=1.8,
        columnspacing=1,
    )
    ax = fig.add_axes([0.60, 0.563, 0.36, 0.26])
    ax.set_title("B    Which color differences repeat?", loc="left", pad=14)
    ax.axvline(0, ls="--", color=SUB, lw=1.5)
    for k in (1, 2, 3):
        matched = pairs(a, k)
        r = compare(matched, c)
        estimates = np.array(
            [
                transfer(stats_spx(matched), t)["alpha"] * np.linalg.norm(t) / np.sqrt(2)
                for t in optical(z[~z.event])[1:]
            ]
        )
        err = np.hypot(r["err"] * rms, estimates.std() * np.sqrt(len(estimates) - 1))
        color = TEAL if k == 1 else SUB
        ax.scatter(r["mobile"] * rms, 3-k-.13, marker="D", color=GOLD, s=32)
        ax.scatter(r["fake"] * rms, 3-k-.13, marker="x", color=PLUM, s=45)
        ax.errorbar(
            r["alpha"] * rms, 3 - k, xerr=err, fmt="o", ms=8, lw=2.4, color=color, capsize=4
        )
        ax.text(
            r["alpha"] * rms,
            3 - k + 0.19,
            f"{r['alpha'] * rms:.0f} ± {err:.0f}",
            ha="center",
            color=color,
            weight="bold",
        )
    ax.set_yticks([2, 1, 0], ["0.92 − 3.09", "1.36 − 4.13", "2.03 − 4.74"])
    ax.set_ylim(-0.54, 2.56)
    ax.set_xlim(-43, 108)
    ax.set_ylabel("Median wavelengths (µm)")
    ax.set_xlabel("Optical-shaped difference (µJy rms)")
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    ax.text(
        0,
        -0.335,
        "Diamond: free position. Cross: equal pulse through both PSFs.",
        color=SUB,
        transform=ax.transAxes,
        fontsize=9.4,
    )
    ax = fig.add_axes([0.074, 0.125, 0.424, 0.259])
    ax.set_title("C    WISE at 3.4 µm gave a mixed result", loc="left", pad=14)
    ax.axvline(0, color=SUB, ls="--", lw=1.4)
    ax.axvline(1, color=GOLD, ls=":", lw=1.7)
    ax.text(
        1,
        3.32,
        "Same as optical",
        ha="center",
        color=GOLD,
        fontsize=9,
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.5},
    )
    for j, (part, lo, hi, label) in enumerate(
        [
            (1, 0, 58119, "2014–17   reserved"),
            (0, 58119, 59580, "2018–21   training"),
            (1, 59580, 1e6, "2022–24   reserved"),
        ]
    ):
        d = wise(data, 1, part)
        d = d[(d.t >= lo) & (d.t < hi)]
        m = transfer(stats(d, "ayj"), c)
        null = [
            transfer(stats(d, k), c)["alpha"]
            for k in d
            if k.startswith(("ring", "J")) and "_" not in k
        ]
        se = max(m["formal"], m["jack"], np.sqrt(np.mean(np.square(null))))
        color = PLUM if part else SUB
        ax.errorbar(m["alpha"], 2.65 - j, xerr=se, color=color, fmt="o", ms=7, capsize=3, lw=2)
        ax.text(-0.98, 2.65 - j, label, va="center", color=color, fontsize=10)
    ax.set_xlim(-1.03, 1.31)
    ax.set_ylim(0.05, 3.7)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xlabel("Pulse scale relative to optical r")
    ax.text(
        0.0,
        -0.34,
        "Training missed the threshold. Its weak waveform predicted the reserved data.",
        color=SUB,
        transform=ax.transAxes,
        fontsize=9.3,
    )
    fig.text(0.60, 0.402, "D    Where does the WISE signal fall?", fontsize=12, weight="bold")
    ax = fig.add_axes([0.60, 0.115, 0.204, 0.262])
    m = data["map_reserve"]
    u = m.pulse.to_numpy().reshape(37, 37)
    pic = ax.imshow(
        u,
        origin="lower",
        extent=[-18.5, 18.5, -18.5, 18.5],
        norm=TwoSlopeNorm(0, -6, 6),
        cmap="RdBu_r",
        interpolation="nearest",
    )
    ax.set_xlim(18.5, -18.5)
    ax.scatter([0], [0], s=155, facecolors="none", edgecolors=INK, lw=1.6)
    ax.scatter([-11.62], [5.0], s=95, marker="x", color=INK, lw=1.6)
    ax.set_xlabel("East offset (arcsec)")
    ax.set_ylabel("North offset (arcsec)")
    ax.set_xticks([15, 0, -15])
    ax.set_yticks([-15, 0, 15])
    cb = fig.colorbar(pic, cax=fig.add_axes([0.803, 0.115, 0.010, 0.262]), ticks=[-6, 0, 6])
    cb.ax.tick_params(labelsize=9)
    fig.text(
        0.85,
        0.333,
        "○   Gaia22ayj\n×   Bright neighbor",
        fontsize=10,
        linespacing=1.6,
        weight="bold",
    )
    fig.text(
        0.85,
        0.171,
        "Reserved frames\nPulse per pixel\n(µJy rms) after\nsubtracting the\nbright star",
        fontsize=10,
        linespacing=1.38,
        color=SUB,
    )
    fig.text(
        0.60, 0.036, "Same WISE photons as panel C. The peak lies 1″ east.", color=SUB, fontsize=9.3
    )
    fig.savefig(dest, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    import sys

    from verify import load

    draw(load(), sys.argv[1] if len(sys.argv) > 1 else "pulse.png")
