"""The TESS ratio, an independent fold, longer history and actual field."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from measure import asn, design, history, imfit, jk, tess_rows, window
from sectors import H
from timing import ORB, orbit, phase, regress, trig

INK = "#152b42"
RUST = "#b44b23"
BLUE = "#066d80"
GREY = "#64748a"
PAPER = "#ffffff"


def folded(a):
    t = a["t"]
    x, y = design(t, a["f"], 90, a)
    angles = (phase(t, H) - orbit(t)) % 1
    cell = np.floor(angles * 10).astype(int)
    e = a["e"]
    j = np.arange(x.shape[1] - 6, x.shape[1] - 4)
    nuisance = np.delete(x, j, axis=1)

    def bins(v, k):
        w = e[k] ** -2
        return np.bincount(cell[k], weights=w * v[k], minlength=10) / np.bincount(
            cell[k], weights=w, minlength=10
        )

    def curve(k):
        b = regress(x[k], y[k])[0]
        return bins((y - nuisance @ np.delete(b, j)) * e, k)

    g = np.floor(t)
    use = np.ones(len(t), bool)
    err = jk(np.array([curve(g != i) for i in np.unique(g)]))
    b = regress(x, y)[0]
    u = np.linspace(0, 1, 400)
    return (
        np.arange(0.05, 1, 0.1),
        curve(use),
        err,
        u,
        trig(u) @ b[j] * np.sinc(90 * (1 / H[1] - 1 / ORB) / 86400),
    )


def xray_row(fig, head, s):
    """Simultaneous observables. The independent variable in F is also measured."""
    from xmm import system, DAY, CLOCK, ORB, deletion

    head(0.066, 0.282, "E    One visit, two different strongest pulses")
    ax = fig.add_axes([0.076, 0.091, 0.39, 0.17])
    freq = 1 / np.sqrt(CLOCK[1] ** 2 + 4 * CLOCK[2] * (60571.7 - CLOCK[0]))
    grid = np.linspace(314.0, 332.0, 221)
    for key, label, col in [("B", "Blue light", "#245eae"), ("X", "X-rays", "#803c85")]:
        vals = []
        for period in grid:
            a, y = system(s[key], [(1, 0)], DAY / period - freq)
            h = a.T @ y
            vals.append(h @ np.linalg.solve(a.T @ a, h))
        ax.plot(grid, np.array(vals) / max(vals), label=label, color=col, lw=2.1)
    for x, name in ((DAY / freq, "Spin"), (DAY / (freq - 1 / ORB), "Beat")):
        ax.axvline(x, color=GREY, lw=1, ls=":", zorder=-2)
        ax.text(x, 1.055, name, ha="center", fontsize=10, color=INK)
    ax.set(
        xlim=(314, 332),
        ylim=(0, 1.23),
        xlabel="Trial period (seconds)",
        ylabel="One-wave fit gain\n(relative to each peak)",
    )
    ax.legend(loc="upper right", fontsize=9, frameon=False)
    fig.text(
        0.076,
        0.040,
        "XMM-Newton  •  18–19 Sep 2024. Each curve is scaled to its own maximum.",
        color=GREY,
        fontsize=9,
    )
    head(0.548, 0.282, "F    A simple echo cannot explain both rhythms")
    ax = fig.add_axes([0.562, 0.091, 0.398, 0.17])
    z = np.linspace(0.0, 2.25)
    floor = np.cos(np.pi * 60 * freq / DAY) * np.cos(np.pi * 60 * (freq - 1 / ORB) / DAY)
    ax.fill_between(z, z * floor, z / floor, color="#e0eae5", label="Echoes spread over ≤60 s")
    ax.plot(z, z, ls="--", lw=1.2, color="#38614e", label="Exact copy")
    b, x = s["B"], s["X"]
    v = deletion(b, x, 1)[0]
    err = np.max([deletion(b, x, k)[2] for k in (1, 2, 3)], axis=0)
    ax.errorbar(
        abs(v[2]),
        abs(v[5]),
        xerr=err[2],
        yerr=[[min(err[5], abs(v[5]))], [err[5]]],
        fmt="o",
        color=INK,
        ms=8,
        capsize=4,
        lw=2,
    )
    ax.text(abs(v[2]), 0.53, "Measured together", ha="center", fontsize=10, weight="bold")
    ax.set(
        xlim=(0, 2.22),
        ylim=(-0.05, 2.1),
        xlabel="Blue light  •  beat / spin",
        ylabel="X-rays  •  beat / spin",
    )
    ax.legend(loc="upper left", fontsize=9, frameon=False)
    fig.text(
        0.562,
        0.040,
        "Bars show paired window sensitivity, truncated at zero. The X-ray beat is weak.",
        color=GREY,
        fontsize=9,
    )


def chart(z, gd, path, samples):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10.6,
            "axes.edgecolor": "#b9c7d2",
            "axes.labelcolor": INK,
            "axes.titlesize": 13,
            "xtick.color": INK,
            "ytick.color": INK,
            "text.color": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.color": "#e0e6ea",
            "axes.axisbelow": True,
        }
    )
    fig = plt.figure(figsize=(14.5, 13.2), facecolor=PAPER)

    def head(x, y, txt):
        fig.text(x, y, txt, fontsize=13, weight="bold", ha="left", va="bottom")

    fig.text(
        0.066,
        0.943,
        "J1912−4410   /   The fundamental beat grew stronger in 2025",
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.067,
        0.902,
        "The white dwarf turns every 319.4 s.  The 326.6 s beat tracks its rotation relative to its companion.  Both are visible in 2025.",
        fontsize=12,
        color=GREY,
    )
    head(0.066, 0.842, "A    Fundamental amplitudes in one TESS band")
    ax = fig.add_axes([0.076, 0.566, 0.39, 0.246])
    rows = list(tess_rows(z))
    ax.axhline(1, ls="--", color=GREY, lw=1.3)
    ax.text(-0.37, 1.04, "Equal strength", color=GREY, fontsize=9)
    for i, (s, n, v, e, scale, halves, alt) in enumerate(rows):
        ax.plot([i - 0.1, i + 0.1], halves, "s", color="#9ab5bf", markersize=5)
        ax.errorbar(i, v[8], scale, fmt="o", ms=9, capsize=5, lw=2.1, color=RUST)
        ax.text(
            i,
            v[8] + scale + 0.07,
            f"{v[8]:.2f} ± {scale:.2f}",
            ha="center",
            fontsize=10.5,
            weight="bold",
            color=RUST,
        )
    ax.set(
        xticks=[0, 1, 2],
        xticklabels=["Jul 2023  ·  S67", "Jul 2025  ·  S94", "May–Jun 2026  ·  S104"],
        ylim=(0, 1.51),
        xlim=(-0.43, 2.43),
        ylabel="Beat / spin semiamplitude",
    )
    ax.grid(axis="x", visible=False)
    fig.text(
        0.076,
        0.504,
        "Squares show sector halves. Bars include extraction and time-block sensitivity.",
        color=GREY,
        fontsize=9.3,
    )
    head(0.548, 0.842, "B    Ground observers saw the same 2025 peak")
    ax = fig.add_axes([0.562, 0.566, 0.398, 0.246])
    a = asn(gd, "curve", np.mean(window(z, 94)))
    x, y, e, u, line = folded(a)
    ax.axvline(0.318406, color="#c77e5e", alpha=0.7, lw=1.6, label="TESS peak")
    ax.plot(u, line, color=RUST, lw=2.3, label="326.6 s fit")
    ax.errorbar(x, y, e, fmt="o", color=INK, ms=5, capsize=3, lw=1.2, label="ASAS-SN g")
    ax.set(
        xlim=(0, 1),
        xticks=np.arange(0, 1.01, 0.2),
        ylabel="Beat light  (mJy)",
        ylim=(-0.175, 0.205),
    )
    ax.legend(
        frameon=False,
        loc="upper center",
        fontsize=8.8,
        ncol=3,
        columnspacing=1.05,
        handlelength=1.65,
    )
    fig.text(
        0.562,
        0.504,
        "Fit scores  •  326.6 s beat 44.2   /   best 516 s alias 5.1   •   260 measurements",
        color=GREY,
        fontsize=9.3,
    )
    head(0.066, 0.436, "C    The beat was also strong before discovery")
    ax = fig.add_axes([0.076, 0.133, 0.39, 0.273])
    for i, filt in enumerate(["V", "g"]):
        rec = [a for a in history(gd) if a[0] == filt]
        for k, label, col in [(1, "Beat", RUST), (0, "Spin", BLUE)]:
            years = [r[1] + 0.5 + (i - 0.5) * 0.25 + (1 - 2 * k) * 0.09 for r in rec]
            ys = [r[3][k] for r in rec]
            errs = [max(r[4][k], abs(r[5][k] - r[3][k])) for r in rec]
            ax.errorbar(
                years,
                ys,
                [np.minimum(ys, errs), errs],
                fmt="o" if i else "s",
                mfc=col if i else PAPER,
                mec=col,
                ms=5.7,
                lw=1.4,
                capsize=2.6,
                color=col,
                label=f"{label}  ·  {filt}",
            )
    ax.set(
        ylim=(0, 0.245),
        xticks=np.arange(2014, 2027, 2),
        ylabel="ASAS-SN semiamplitude  (mJy)",
        xlim=(2013.9, 2027.15),
    )
    ax.legend(frameon=False, ncol=2, fontsize=9.5, loc="upper right")
    fig.text(
        0.076,
        0.077,
        "Calendar years. Bars include reduction differences and stop at zero. Weak amplitudes are biased high.",
        fontsize=8.6,
        color=GREY,
    )
    head(0.548, 0.436, "D    Where the 2025 flashes came from")
    maps, centres, err, delta = imfit(z, 94)
    x0, y0, _ = z["pos94"]
    for i, title in enumerate(["Spin", "Beat"]):
        ax = fig.add_axes([0.548 + 0.176 * i, 0.141, 0.173, 0.262])
        ax.grid(False)
        im = ax.imshow(
            maps[i], vmin=-0.25, vmax=1.0, origin="lower", cmap="magma", interpolation="nearest"
        )
        ax.plot(x0, y0, "+", ms=19, lw=1.2, mew=1.1, color="white")
        ax.scatter(*centres[i], s=120, edgecolor="#77e7f4", facecolor="none", lw=1.4)
        ax.text(
            0.06, 0.90, title, transform=ax.transAxes, fontsize=11, color="white", weight="bold"
        )
        ax.set(xticks=[], yticks=[], xlim=(1.5, 9.5), ylim=(1.5, 9.5))
        ax.plot([2, 3], [2.18, 2.18], color="white", lw=2)
        ax.text(3.3, 2.18, "21″", va="center", color="white", fontsize=9)
    cb = fig.colorbar(im, cax=fig.add_axes([0.912, 0.153, 0.012, 0.239]))
    cb.set_label("Coherent light  (e⁻/s per pixel)", fontsize=9.8)
    fig.text(
        0.55,
        0.098,
        "White cross marks J1912. Circles mark the two centres, 0.09 pixel apart.",
        fontsize=9.5,
    )
    fig.text(
        0.55,
        0.075,
        "TESS cannot resolve the faint star 7.6″ from J1912.",
        color=GREY,
        fontsize=9.5,
    )
    # Preserve the scale and spacing of the optical panels.
    frac = 9.35 / 13.2
    for axis in list(fig.axes):
        x, y, w, h = axis.get_position(original=True).bounds
        axis.set_position([x, 1 - (1 - y) * frac, w, h * frac])
    for note in fig.texts:
        x, y = note.get_position()
        note.set_position((x, 1 - (1 - y) * frac))
    xray_row(fig, head, samples)
    fig.text(
        0.066,
        0.012,
        "Sources    NASA TESS  /  ASAS-SN Sky Patrol V3  /  ESA XMM-Newton     •     Spin clock from Hodge et al. and orbit from Pelisoli et al.     •     Errors on the ground fold use whole days.",
        fontsize=9.2,
        color=GREY,
    )
    fig.savefig(path, dpi=175)
    plt.close(fig)
