"""One figure from the offline data. Geometry on the sky and the detector evidence."""

import warnings
import numpy as np
from verify import BASE, astrometry, estimate, matrix, read, wrapped
from forecast import DIST, PHASE, RATE, REF, TURN
from orbits import model
from validation import scores
from imaging import uv
from geometry import RAD
from orbits import deg
from matplotlib import pyplot as plt
from matplotlib.patches import Circle

INK = "#102c44"
TEAL = "#007e73"
RED = "#c54d20"
GRAY = "#576879"
BG = "#eff4f7"


def caption(ax, txt):
    ax.set_title(txt, loc="left", fontsize=13, pad=12, fontweight="bold", color=INK)


def page(o, d, raw, z):
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#b8c9d1",
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "axes.titlecolor": INK,
            "font.family": "DejaVu Sans",
        }
    )
    fig = plt.figure(figsize=(14, 10), facecolor="white")
    fig.text(
        0.051,
        0.952,
        "Uranus XXVIII   /   Which path did the moon take?",
        fontsize=23,
        weight="bold",
    )
    fig.text(
        0.052,
        0.911,
        "Of seven predictions from 2025, only the 614-turn orbit lands on the moving light in 2026.",
        fontsize=13,
        color=GRAY,
    )
    a = fig.add_axes([0.045, 0.518, 0.326, 0.324])
    a.set_aspect("equal")
    a.set(xlim=(-6, 6), ylim=(-5.85, 5.85))
    a.axis("off")
    caption(a, "A    Seven predictions on the sky")
    t = 61321.11
    S = np.array(
        [
            [np.interp(t, o["t"].ravel(), o["S"][..., i, j].ravel()) for j in range(2)]
            for i in range(2)
        ]
    )
    b = np.interp(t, o["t"].ravel(), o["b"].ravel())
    te = t - b / 299792.458 / 86400.0
    theta = deg((PHASE[0] + (te - REF[0]) * RATE) % 360)
    q = uv(theta) @ S.T * (DIST * RAD / b)[:, None]
    a.add_patch(Circle((0, 0), 25559 * RAD / b, fc="#a7e0e3", ec="#62adb6"))
    a.text(0, 0, "Uranus", ha="center", va="center", fontsize=12, weight="bold")
    for r in [42000, 44700, 45661, 47626, 48300, 51149, 56225]:
        v = uv(np.linspace(0, 2 * np.pi, 361)) @ S.T * (r * RAD / b)
        a.plot(
            -v[:, 0],
            v[:, 1],
            color=INK if r == 56225 else "#9cb1bd",
            lw=1.2 if r in (51149, 56225) else 0.6,
            ls="--" if r == 56225 else "-",
        )
    for k, (east, north) in zip(TURN, q):
        win = k == 614
        a.plot(
            -east,
            north,
            "o",
            ms=10 if win else 6,
            mec="white",
            mfc=TEAL if win else RED,
            zorder=4,
        )
        a.text(
            -east * 1.235,
            north * 1.19,
            str(k),
            color=TEAL if win else RED,
            ha="center",
            va="center",
            weight="bold" if win else "normal",
            fontsize=11,
        )
    a.text(-5.62, 4.56, "N ↑\nE ←", ha="left", va="center", fontsize=9)
    a.plot([-5.55, -4.55], [-4.4, -4.4], lw=2, color=INK)
    a.text(-5.05, -5.2, "1″", ha="center")
    a.text(
        0.5,
        -0.045,
        "8 Oct 2026   ·   MJD 61321.110 TDB   ·   diagram",
        transform=a.transAxes,
        ha="center",
        color=GRAY,
        fontsize=9,
    )
    # Show the actual two detector groups with common intensity scale.
    fig.text(
        0.406,
        0.855,
        "B    The prediction lands on a moving point of light",
        weight="bold",
        fontsize=13,
    )
    for j, (idx, lab) in enumerate([(slice(0, 5), "A"), (slice(5, 10), "B")]):
        ax = fig.add_axes([0.406, 0.735 - j * 0.153, 0.532, 0.103])
        use = raw[2, idx, 1, 0] >= 5
        im = np.nanmean(o["crops"][idx][use], axis=0)
        ax.imshow(
            im,
            origin="lower",
            extent=[-5.05, 5.05, -1650, 1650],
            cmap="magma",
            interpolation="nearest",
            aspect="auto",
            vmin=-0.28,
            vmax=1.0,
        )
        ax.set(
            yticks=[-1000, 0, 1000],
            yticklabels=["−1", "0", "+1"],
            xticks=[-4, -2, 0, 2, 4],
        )
        ax.text(
            0.018,
            0.74,
            "Module " + lab,
            transform=ax.transAxes,
            color="w",
            weight="bold",
            fontsize=10,
        )
        ax.text(
            0.98,
            0.74,
            f"{use.sum()} exposures",
            transform=ax.transAxes,
            color="w",
            ha="right",
            fontsize=9,
        )
        for sign in [-1, 1]:
            ax.plot([0, 0], [sign * 850, sign * 1600], color="#81f8ef", lw=1.4)
            ax.plot([sign * 1.05, sign * 1.6], [0, 0], color="#81f8ef", lw=1.4)
        if not j:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Longitude from the 614-turn prediction (degrees)")
    fig.text(
        0.364,
        0.708,
        "Radial offset (1,000 km)",
        rotation=90,
        ha="center",
        va="center",
        fontsize=9,
        color=GRAY,
    )
    fig.text(
        0.406,
        0.501,
        "F140M residual light, same scale. Cyan marks the forecast. Angular and radial scales differ.",
        fontsize=9,
        color=GRAY,
    )
    c = fig.add_axes([0.066, 0.144, 0.411, 0.27])
    caption(c, "C    Only one forecast recovers the moon")
    for j, col, name in [(0, INK, "Module A"), (1, RED, "Module B")]:
        v = np.array([scores(s[j * 5 : j * 5 + 5].sum(0))[0] for s in raw])
        c.scatter(
            TURN + (j - 0.5) * 0.32,
            v,
            marker=["s", "^"][j],
            color=col,
            s=38,
            label=name,
            zorder=3,
        )
    c.axhline(0, c="#a9bdc8", lw=1)
    c.axhline(4, c=GRAY, lw=1, ls="--")
    c.text(617.94, 4.37, "Screening threshold", ha="right", color=GRAY, fontsize=9)
    c.scatter(
        TURN,
        z[:, 0],
        marker="o",
        s=82,
        facecolors="none",
        edgecolors=TEAL,
        lw=2,
        label="Combined",
        zorder=4,
    )
    c.set(
        xlim=(611.45, 618.55),
        ylim=(-5.7, 13.4),
        xticks=TURN,
        xlabel="Whole turns between February and October 2025",
        ylabel="Signal / empirical scatter",
    )
    c.legend(loc="upper right", frameon=False, fontsize=9)
    c.text(614.25, 11.45, f"{z[2,0]:.1f}", color=TEAL, weight="bold")
    fig.text(
        0.066,
        0.065,
        "3 of 3,600 grid rotations score at least as highly. Nearby rotations overlap.",
        fontsize=9,
        color=GRAY,
    )
    fig.text(
        0.549,
        0.433,
        "D    How closely do the positions agree?",
        weight="bold",
        fontsize=13,
    )
    for j, (name, col, start) in enumerate(
        zip(
            ["Feb 2025", "Oct 2025", "Oct 2026"],
            [INK, INK, TEAL],
            [0.551, 0.689, 0.827],
        )
    ):
        ax = fig.add_axes([start, 0.144, 0.122, 0.27])
        b = d[d[:, 0] == j]
        p = estimate(d, dims=2)[0]
        u = model(p, RATE[2], b)
        residual = wrapped(b[:, 2] - np.rad2deg(np.arctan2(u[:, 1], u[:, 0])))
        dx = (b[:, 1] - b[:, 1].min()) * 24
        err = np.rad2deg(np.hypot(110.0, 90.0) / b[:, 3])
        ax.axhline(0, lw=1, color=RED, ls="--")
        ax.errorbar(
            dx,
            residual,
            yerr=err,
            marker="o",
            ms=4,
            lw=0,
            elinewidth=1.1,
            capsize=2,
            color=col,
        )
        ax.set(
            xlim=(-0.55, 6.5),
            ylim=(-0.56, 0.56),
            xticks=[0, 2, 4, 6],
            yticks=[-0.4, -0.2, 0, 0.2, 0.4],
        )
        ax.text(
            0.5,
            0.92,
            name,
            transform=ax.transAxes,
            ha="center",
            fontsize=10,
            weight="bold",
        )
        if j:
            ax.set_yticklabels([])
        else:
            ax.set_ylabel("Observed − circular fit (degrees)")
    fig.text(
        0.75,
        0.098,
        "Hours from first measured position in each visit",
        ha="center",
        fontsize=10,
    )
    fig.text(
        0.55,
        0.065,
        "Errors include a shared pointing allowance. The circular fit uses all three visits.",
        fontsize=9,
        color=GRAY,
    )
    fig.text(
        0.051,
        0.02,
        "JWST / NIRCam   •   GO 6379, DDT 9482 and CAL 8975   •   Moon discovered by El Moutamid et al. (2025)",
        fontsize=9,
        color=GRAY,
    )
    fig.savefig(BASE / "orbit.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    warnings.filterwarnings(
        "ignore", message="All-NaN slice encountered|Mean of empty slice"
    )
    o = read()
    d = astrometry(o)
    raw, z, _ = matrix(o, d)
    page(o, d, raw, z)
