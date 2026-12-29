"""One evidence figure from the reduced spectra and directly imaged photons."""

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter

from checks import acq, nuv, transverse
from legacy import CIV, C
from spectra import metrics, weights

INK = "#172e45"
MUTED = "#465b70"
OLD = "#186aa1"
NEW = "#b63f1a"
DARK = "#166556"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10.3,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#bdcad4",
        "axes.labelcolor": INK,
        "ytick.color": MUTED,
        "xtick.color": MUTED,
        "text.color": INK,
        "axes.titlecolor": INK,
        "savefig.facecolor": "white",
        "axes.labelsize": 10.2,
        "axes.titlepad": 10.0,
    }
)


def title(ax, letter, text):
    ax.set_title(letter + "   " + text, loc="left", fontsize=12.6)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e2eaf0", lw=0.7)


def direct(ax, d):
    ax.axis("off")
    title(ax, "A", "The center brightened in separate images")
    for j, y in enumerate(["24", "26"]):
        arr = d[y + "acq1"]
        rates, (cy, cx) = acq(arr)
        p = ax.inset_axes([0.502 * j, 0.23, 0.492, 0.73])
        a = gaussian_filter(arr.astype(float), 1.4)[
            cy - 35 : cy + 36, cx - 49 : cx + 50
        ]
        p.imshow(
            a,
            cmap="inferno",
            origin="lower",
            norm=mpl.colors.PowerNorm(0.58, vmin=0.04, vmax=11.4),
            interpolation="nearest",
        )
        p.text(
            0.055, 0.86, "20" + y, color="white", weight="bold", transform=p.transAxes
        )
        p.text(
            0.055,
            0.07,
            f"{rates[0, 2]:.1f} counts/s",
            color="white",
            transform=p.transAxes,
        )
        p.plot([73, 92], [8, 8], color="white", lw=1.6)
        p.text(82.5, 11, "0.5″", ha="center", color="white", fontsize=9)
        p.axis("off")
    ax.text(
        0.004,
        0.125,
        "COS near-UV acquisition  ·  same stretch and 52 s exposure",
        transform=ax.transAxes,
        color=MUTED,
    )
    ax.text(
        0.004,
        0.025,
        "Rates inside 20 pixels. Aperture optics distort the image.",
        transform=ax.transAxes,
        color=MUTED,
    )


def profiles(ax, d):
    title(ax, "B", "More of the light fell near the peak")
    for k, ls, ion in [(1, "-", "1909"), (2, "--", "2326")]:
        for y, c in [("24", OLD), ("26", NEW)]:
            t = np.mean(
                [transverse(d[y + "n" + str(k) + f + "sky"], k)[1] for f in ["1", "4"]],
                axis=0,
            )
            ax.plot(
                np.arange(-28, 29),
                100 * t / t.sum(),
                color=c,
                ls=ls,
                lw=2,
                label="20" + y + "   " + ion + " Å",
            )
    ax.set(
        xlim=(-28, 28),
        ylim=(-0.2, 9.7),
        xlabel="Position across the spectrum (detector rows)",
        ylabel="Line light per row (%)",
    )
    ax.legend(frameon=False, fontsize=9.4, loc="upper right")
    ax.text(
        0.98,
        0.225,
        "Continuum also sharpened",
        transform=ax.transAxes,
        ha="right",
        color=MUTED,
        fontsize=9,
    )


def complex_panel(ax, d, k):
    title(ax, "CD"[k - 1], ["C III] near 1909 Å", "C II] blend near 2326 Å"][k - 1])
    a, b = [d[y + "n" + str(k)] for y in ["24", "26"]]
    (v, p), (u, q) = [nuv(s, k) for s in [a, b]]
    ratio = u[0] / v[0]
    for spec, curve, c, lab in [(a, p, OLD, "2024"), (b, q, NEW, "2026")]:
        w = spec[0]
        err = np.hypot(spec[2], 0.05 * curve)
        ax.fill_between(w, curve - err, curve + err, color=c, alpha=0.2, lw=0)
        ax.plot(w, curve, color=c, lw=1.55, label=lab)
    ax.plot(a[0], ratio * p, ls="--", lw=1.6, color=INK, label=f"2024 × {ratio:.2f}")
    ax.set(
        xlim=[(1905.0, 1911.0), (2322.0, 2330.0)][k - 1],
        ylim=(-40, 940),
        ylabel="Flux density (10⁻¹⁴ cgs / Å)",
        xlabel="Vacuum wavelength (Å)",
    )
    ax.legend(frameon=False, loc="upper right", fontsize=9.2)
    ax.text(
        0.03,
        0.906,
        f"{v[3] * 100:.0f} → {u[3] * 100:.0f}%",
        color=INK,
        weight="bold",
        transform=ax.transAxes,
        fontsize=11,
    )
    ax.text(0.03, 0.806, "in 0.60 Å", color=MUTED, transform=ax.transAxes, fontsize=9)
    ax.text(
        0.03,
        0.706,
        f"EW {v[0] / v[2]:.1f} → {u[0] / u[2]:.1f} Å",
        transform=ax.transAxes,
        color=MUTED,
        fontsize=9,
    )


def far_panel(ax, d, yr):
    spec = d[yr + "C"]
    base = weights(spec)[1]
    r = metrics(spec)[1][0]
    title(
        ax, "E" if yr == "24" else "F", "20" + yr + f"   ·   C IV ratio {r:.2f} ± 0.07"
    )
    ax.axvspan(-60, 30, facecolor="#f1ebe0", alpha=0.75, zorder=-1)
    w, y, e = spec[:3]
    for n, c in enumerate([DARK, "#883b82"]):
        v = (w / CIV[n] - 1) * C
        ii = abs(v + 30) < 202
        ax.fill_between(
            v[ii], (y - base - e)[ii], (y - base + e)[ii], color=c, alpha=0.19, lw=0
        )
        ax.plot(v[ii], (y - base)[ii], label=f"{CIV[n]:.0f} Å", lw=1.4, color=c)
    ax.set(
        xlim=(-210, 150),
        ylim=(-10, 320),
        ylabel="Flux density (10⁻¹⁴ cgs / Å)",
        xlabel="Apparent velocity relative to each line (km/s)",
    )
    ax.legend(frameon=False, loc="upper right", fontsize=9.4)
    ax.text(
        0.03,
        0.917,
        "Equal profiles would coincide",
        fontsize=9,
        color=MUTED,
        transform=ax.transAxes,
    )


def main():
    fig, ax = plt.subplots(
        3, 2, figsize=(13.6, 12.25), gridspec_kw={"height_ratios": [1, 1.02, 1.02]}
    )
    fig.subplots_adjust(
        top=0.847, bottom=0.083, left=0.078, right=0.976, hspace=0.475, wspace=0.225
    )
    fig.text(
        0.077,
        0.952,
        "R Aquarii   /   A brighter ultraviolet core",
        fontsize=23,
        color=INK,
        weight="bold",
    )
    fig.text(
        0.078,
        0.916,
        "The UV continuum roughly doubled. The 1909 Å feature grew faster, and both carbon peaks sharpened.",
        fontsize=12.2,
    )
    fig.text(
        0.078,
        0.891,
        "A separate prediction failed. The measured far-UV ratio fell below one in 2025, and the 2026 far-UV exposure was lost.",
        fontsize=11,
        color=MUTED,
    )
    with np.load("spectra.npz") as d:
        direct(ax[0, 0], d)
        profiles(ax[0, 1], d)
        for j in [0, 1]:
            complex_panel(ax[1, j], d, j + 1)
            far_panel(ax[2, j], d, ["24", "25"][j])
    fig.text(
        0.077,
        0.023,
        "HST / COS  ·  GO 17451  ·  PI R. Sankrit       |       Shading in E–F marks −60 to +30 km/s. Pointing and gas motion both affect apparent velocity.",
        fontsize=9.4,
        color=MUTED,
    )
    fig.savefig("carbon.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
