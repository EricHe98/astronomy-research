"""Draw from packet arrays and fitted models. No web fonts or catalogue images."""

import limits as lim
import numpy as np
import sky
import timing

INK = "#142d43"
MUTED = "#466074"
TEAL = "#00796f"
RUST = "#b8471c"
BLUE = "#265baa"
GRAY = "#d8e1e7"


def render(d, x, meta, preds, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.edgecolor": GRAY,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
            "axes.axisbelow": True,
            "axes.titleweight": "bold",
            "legend.fontsize": 9,
            "axes.labelpad": 5,
        }
    )
    fig, ax = plt.subplots(2, 2, figsize=(13.2, 9.4))
    fig.subplots_adjust(top=0.806, bottom=0.112, left=0.078, right=0.97, wspace=0.235, hspace=0.52)
    fig.text(
        0.045,
        0.944,
        "HD 158485   /   A Webb reference star with two clocks",
        size=21,
        weight="bold",
    )
    fig.text(
        0.046,
        0.903,
        "Gaia sees very little motion of the combined light. That puts the assumed brightness contrast in doubt.",
        size=13,
        color=MUTED,
    )

    def heading(a, letter, title, sub):
        a.text(0, 1.143, letter + "    " + title, transform=a.transAxes, size=12.8, weight="bold")
        a.text(0, 1.045, sub, transform=a.transAxes, color=MUTED, size=9.7)
        a.grid(axis="y", lw=0.6, color=GRAY)

    a = ax[0, 0]
    heading(
        a,
        "A",
        "Why a small wobble matters",
        "Illustrative cross-section along the line joining the two stars",
    )
    a.axis("off")
    a.set_xlim(-0.13, 1.13)
    a.set_ylim(0, 1)
    m = lim.decomposition(x, d["band"])
    a.plot([0, 1], [0.68, 0.68], lw=1.2, color=MUTED)
    for z, c, name, s in [(0, BLUE, "Star A", 1230), (1, TEAL, "Star B", 970)]:
        a.scatter(z, 0.68, s=s, color=c, zorder=3)
        a.text(z, 0.835, name, ha="center", weight="bold", size=11, color=c)
    for z, c, hh, txt in [
        (m[3], RUST, 0.38, "Centre of light"),
        (m[2], INK, 0.91, "Centre of mass"),
    ]:
        a.plot([z, z], [0.68, hh], c=c, lw=1.5)
        a.scatter(z, 0.68, s=72, color=c, zorder=3)
        a.text(
            z,
            hh + (0.024 if hh > 0.68 else -0.077),
            txt,
            size=10.5,
            color=c,
            ha="center",
            weight="bold",
        )
    a.annotate(
        "",
        xy=(m[2], 0.565),
        xytext=(m[3], 0.565),
        arrowprops={"arrowstyle": "<->", "color": RUST, "lw": 1.7},
    )
    a.text(0.49, 0.521, "13% of the separation", color=RUST, size=10)
    a.text(
        0.5,
        0.115,
        "Published example   •   B has 45% of the mass",
        ha="center",
        weight="bold",
        size=11,
    )
    a.text(0.5, 0.025, "and would supply about 32% of the visible light.", ha="center", size=11)
    a = ax[0, 1]
    heading(
        a,
        "B",
        "The two stars run early and late",
        "TESS half-sectors   ·   bars show scatter error across three modes",
    )
    c = d["clock"]
    # Plot the frozen forecast to avoid machine-dependent sub-pixel fit changes.
    p = np.r_[*sky.A[:3], sky.A[3] - 57000, 195.26, 239.77]
    phase = ((c[:, 1] - p[3]) / p[0]) % 1
    ph = np.linspace(0, 1, 300)
    g = timing.shape(ph * p[0] + p[3], p)
    # Remove a separate constant + frequency correction per mode.
    y = timing.delays(c)[0]
    H = np.c_[np.ones(len(y)), c[:, 1] - timing.T0]
    model = timing.shape(c[:, 1], p)[:, None] * np.repeat([p[4], -p[5]], 3)
    yy = y - H @ np.linalg.lstsq(H, y - model, rcond=None)[0]
    a.axhline(0, color=GRAY, lw=1)
    for i, (c0, marker, label) in enumerate([(BLUE, "o", "Star A"), (TEAL, "^", "Star B")]):
        subset = yy[:, 3 * i : 3 * i + 3]
        a.errorbar(
            phase,
            subset.mean(axis=1),
            yerr=subset.std(axis=1, ddof=1) / np.sqrt(3),
            fmt=marker,
            ms=3.4,
            color=c0,
            alpha=0.5,
            lw=0.52,
            mew=0,
        )
        a.plot(ph, [p[4], -p[5]][i] * g, color=c0, lw=2.3, label=label)
    a.legend(ncol=2, loc="upper center")
    a.margins(y=0.16)
    a.set(
        xlabel="Fraction of an orbit from periastron", ylabel="Arrival delay (seconds)", xlim=(0, 1)
    )
    a = ax[1, 0]
    heading(
        a,
        "C",
        "The large predicted motion is missing",
        "77 Gaia crossings   ·   sorted by the model after removing sky motion",
    )
    r, W, _ = sky.linear(x, sky.des(x))
    err = x[:, 4]
    expected = np.round(lim.projected_example(x, m), 6)
    j = np.argsort(expected)
    i = np.arange(len(x))
    a.errorbar(
        i,
        (r * err)[j].round(6),
        yerr=err[j],
        fmt=".",
        ms=5,
        lw=0.72,
        color=INK,
        ecolor="#acbdca",
        label="Gaia ± adopted error",
    )
    a.plot(i, expected[j], color=RUST, lw=2, label="Profiled split¹")
    for s, c0, mark, label in [
        (sky.A, TEAL, "o", "383 d fit"),
        (lim.catalogue(meta, "Orbital"), BLUE, "x", "41.7 d fit"),
    ]:
        f = sky.fit_orbit(x, sky.des(x, s))[0]
        v = sky.linear(x, sky.des(x, s))[1] @ (lim.coefficients(f[4], f[3]) * f[2])
        a.scatter(
            i + (0.22 if mark == "x" else -0.22),
            (v * err)[j].round(6),
            s=14,
            color=c0,
            marker=mark,
            label=label,
            lw=0.8,
        )
    a.set(
        xlabel="Crossing rank by predicted displacement",
        ylabel="Along-scan shift (mas)",
        xlim=(-2, len(x) + 1),
    )
    lo, hi = a.get_ylim()
    a.set_ylim(min(lo, -0.66), max(hi, 0.65) + 0.43)
    a.legend(loc="upper left", ncol=2, columnspacing=1)
    a = ax[1, 1]
    heading(
        a,
        "D",
        "Light must track mass more closely",
        "Full nuisance ceiling 1.19 mas   ·   stellar scaling allowed at q ≳ 0.92",
    )
    q = np.linspace(0.60, 1.055, 310)
    mass = q / (1 + q)
    rivals = lim.catalogue(meta, "Orbital")
    bound = np.ceil(100 * lim.stress(x, preds)[:, 3].max()) / 100
    loose = np.ceil(100 * lim.stress(x, preds, rivals, True)[:, 3].max()) / 100
    a.fill_between(q, mass - loose, mass + loose, color="#e5ebf4", label="With alias + drift")
    a.fill_between(q, mass - bound, mass + bound, color="#addcd5", label="One orbit")
    a.plot(q, mass, color=TEAL, lw=1.4, ls="--", label="Equal shares")
    for rival, acc, col in [(rivals, True, BLUE), (None, False, TEAL)]:
        en = lim.envelope(x, preds, rival, acc)
        a.scatter(np.repeat(en[:, 0], 2), en[:, 1:].ravel(), s=7, c=col, zorder=3)
    grid = np.linspace(0.773, 1.032, 210)
    f = np.stack([lim.atmosphere(d["band"], r) for r in grid])
    a.fill_between(grid, f[:, 4], f[:, 5], color="#f5d6c5")
    a.plot(grid, f[:, 3], color=RUST, lw=2, label="Stellar scaling")
    a.scatter([0.818], [m[3]], s=56, c=RUST, zorder=3)
    a.annotate(
        "Lv et al. example¹",
        xy=(0.818, m[3]),
        xytext=(0.853, 0.289),
        fontsize=9.8,
        color=RUST,
        arrowprops={"arrowstyle": "-", "color": RUST},
    )
    a.set(
        xlim=(0.60, 1.055),
        ylim=(0.247, 0.61),
        xlabel="Mass ratio  B / A",
        ylabel="Share of visible light from B",
    )
    a.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    a.legend(loc="upper left", ncol=2, columnspacing=1)
    fig.text(
        0.046,
        0.026,
        "¹ Our Gaia G-band projection of Lv et al. (2026). D assumes four solar masses. Points show paired timing solutions.  1 mas = 0.001 arcsec.",
        size=10,
        color=MUTED,
    )
    fig.savefig(path, dpi=170, metadata={"Software": "Matplotlib"})
    plt.close(fig)
