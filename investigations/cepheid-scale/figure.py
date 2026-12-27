"""Make the four-panel evidence figure from the local packet."""

import numpy as np
from orbit import (
    SPEC,
    fit_case,
    masses,
    phase,
    plate,
    predict_rv,
    rvterms,
    shape,
)


def draw(dest, x, rv, controls, prior):
    import matplotlib as mpl

    mpl.use("Agg")
    import matplotlib.pyplot as plt

    ink = "#152f42"
    blue = "#12618b"
    red = "#bc5028"
    teal = "#07776e"
    gray = "#576977"
    pale = "#e3e9ee"
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.4,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#acbdc8",
            "axes.titlecolor": ink,
            "axes.labelcolor": ink,
            "xtick.color": gray,
            "ytick.color": gray,
            "text.color": ink,
            "legend.frameon": False,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlesize": 13.3,
            "axes.titlepad": 12,
        }
    )
    fig, axs = plt.subplots(2, 2, figsize=(13.5, 9.6))
    fig.subplots_adjust(left=0.082, right=0.965, top=0.862, bottom=0.106, wspace=0.255, hspace=0.43)
    fig.text(0.037, 0.947, "FN Velorum   /   A Cepheid on the scales", weight="bold", size=22)
    fig.text(
        0.038,
        0.906,
        "The orbit fixes the tilt. The hot companion’s temperature still limits the mass estimate.",
        size=13,
        color=gray,
    )
    for ax in axs.flat:
        ax.grid(color=pale, lw=0.68, zorder=-1)
        ax.set_axisbelow(True)
        ax.tick_params(length=3)
    z = fit_case(x)
    W = phase(x, "FN")
    A = shape(W, z)
    y = (
        x[:, 3]
        - plate(x)
        @ np.linalg.lstsq(plate(x) / x[:, 4, None], (x[:, 3] - A) / x[:, 4], rcond=None)[0]
    )
    ax = axs[0, 0]
    ax.set_title("A    The fitted orbit tracks Gaia’s scans")
    ax.axhline(0, lw=1.5, color=red, ls="--", label="No orbital displacement")
    ax.plot([-0.56, 0.51], [-0.56, 0.51], color=teal, lw=2, label="Orbit at spectroscopic phase")
    ax.errorbar(
        A,
        y,
        x[:, 4],
        fmt="o",
        ms=4.5,
        color=blue,
        ecolor="#96b9cd",
        elinewidth=1,
        markeredgecolor="white",
        mew=0.4,
        zorder=3,
        label="89 accepted transits",
    )
    ax.set(
        xlim=(-0.55, 0.50),
        ylim=(-0.60, 0.6),
        xlabel="Fitted motion along Gaia’s scan (mas)",
        ylabel="Measured after removing drift\nand parallax (mas)",
    )
    ax.legend(loc="upper left", fontsize=9, handlelength=2)
    ax.text(0.966, 0.065, "Tilt 62.9°  ·  0.399 mas", ha="right", transform=ax.transAxes, color=ink)
    ax = axs[0, 1]
    ax.set_title("B    The original control test failed")
    # A high raw gain can be won by another binary that fits very poorly.
    # Stabilize marker placement across BLAS implementations at subpixel precision.
    controls = np.round(controls, 7)
    frac = controls[:, 2] / (controls[:, 2] + controls[:, 3])
    ax.scatter(
        controls[:, 2],
        frac * 100,
        s=40,
        color=gray,
        label="24 nearby stars",
        edgecolor="white",
        linewidth=0.65,
        zorder=3,
    )
    ax.axvline(z[5], color=blue, alpha=0.6, ls=":", lw=1.4)
    ax.scatter(
        [z[5]],
        [100 * z[5] / (z[0] + z[5])],
        s=95,
        marker="D",
        color=blue,
        edgecolors="white",
        zorder=3,
    )
    ax.text(z[5] * 0.78, 94, "FN Vel", ha="right", va="center", weight="bold", color=blue)
    for j, label, pos in [(20, "1,719 d", (52, 18)), (23, "464 d", (80, 48))]:
        ax.annotate(
            label,
            (controls[j, 2], 100 * frac[j]),
            xytext=pos,
            arrowprops=dict(arrowstyle="-", color=red, shrinkB=5),
            ha="left",
            color=red,
            fontsize=10,
        )
        ax.scatter(controls[j, 2], 100 * frac[j], color=red, s=44, zorder=4)
    ax.set(
        xscale="log",
        xlim=(0.1, 3200),
        ylim=(-5, 105),
        xlabel="Original score, Δχ² at 471.79 days  (log scale)",
        ylabel="Fraction of residual power removed (%)",
    )
    ax.legend(loc="upper left", fontsize=9)
    ax.text(
        0.04,
        0.745,
        "Two stars score higher.\nBoth have published orbits.",
        transform=ax.transAxes,
        va="top",
        color=gray,
    )
    ax = axs[1, 0]
    ax.set_title("C    A separate speed check")
    p, e, w, tp = SPEC["FN"]
    s = np.linspace(0, 1, 512)
    t = tp + s * p
    torb = rvterms(t)[:, 0] * 21.908
    H = rvterms(rv[:, 0])[:, 0] * 21.908
    corrected = rv[:, 1] - predict_rv(rv)[0] + H
    ax.plot(s, torb, color=teal, lw=2.4, label="Ground orbit, no refit")
    ax.axhline(0, color=red, ls="--", lw=1.35, label="No orbital velocity")
    ax.errorbar(
        ((rv[:, 0] - tp) / p) % 1,
        corrected,
        np.hypot(rv[:, 2], 1.0),
        fmt="o",
        ms=5.4,
        color=blue,
        zorder=3,
        capsize=1.7,
        markeredgecolor="white",
        mew=0.5,
        label="Gaia spectra",
    )
    ax.set(
        xlim=(-0.018, 1.018),
        ylim=(-30, 33),
        xlabel="Fraction of orbit since closest approach",
        ylabel="Orbital velocity (km/s)",
    )
    ax.legend(fontsize=9.1, loc="lower right", handlelength=2.1)
    ax.text(
        0.035,
        0.92,
        "32 spectra · pulsation fitted outside each semester",
        transform=ax.transAxes,
        fontsize=9.3,
    )
    ax = axs[1, 1]
    ax.set_title("D    Temperature changes the answer")
    ang = np.linspace(40, 90, 301)
    ax.axhspan(prior["m1_lower"], prior["m1_upper"], color="#ede6dc", label="Gaia stellar models")
    ax.axhline(6.4, color=gray, ls="--", lw=1.2, label="Geneva period estimate")
    ax.axvspan(z[3] - 4.34, z[3] + 4.34, color=blue, alpha=0.10, lw=0)
    ax.axvline(z[3], color=blue, ls=":", lw=1.5)
    for T, st, col in [(15391, 629, teal), (14535, 500, red)]:
        m = 10 ** (-5.92 + 1.56 * np.log10(T))
        sig = np.hypot(0.037 * np.log(10), 1.56 * st / T)
        lo, hi = [masses(ang, m * np.exp(i * sig)) for i in (-1, 1)]
        ax.fill_between(ang, lo, hi, color=col, alpha=0.095, lw=0)
        ax.plot(ang, masses(ang, m), color=col, lw=2, label=f"Companion at {T:,} K")
        ax.scatter(z[3], masses(z[3], m), s=49, color=col, edgecolor="white", zorder=4)
    ax.set(
        ylim=(1.0, 10.1),
        xlim=(40, 90),
        xlabel="Orbit tilt (degrees, 90° is edge-on)",
        ylabel="Cepheid mass (Suns)",
    )
    ax.legend(loc="upper left", fontsize=9)
    ax.text(
        0.965,
        0.065,
        "Blue strip · ±4.34° benchmark range",
        ha="right",
        fontsize=9.3,
        color=blue,
        transform=ax.transAxes,
    )
    fig.text(
        0.037,
        0.021,
        "A  Fitted to the same scans.     B  Vertical axis added after the test.     C  Bars include a 1 km/s floor.     D  Ribbons include the UV temperature and calibration scatter.",
        fontsize=9.45,
        color=gray,
    )
    fig.savefig(dest, dpi=170, facecolor="white")
    plt.close(fig)
