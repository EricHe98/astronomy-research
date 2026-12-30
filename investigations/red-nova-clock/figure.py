"""The same geometry tested on the sky and in time. No archive/cache calls."""

import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from checks import (
    ROOT,
    NSS,
    np,
    visits,
    load,
    curve,
    remove,
    timed,
    nss_draws,
    recent,
    methods,
    timing_scatter,
    ltte,
)
from sky import plate
from orbit import skyproject, orbit
from alternatives import nuisance, score
from timing import spread, band, predicted

INK = "#162e43"
BLUE = "#176691"
TEAL = "#00776e"
RED = "#bf4c25"
MUTE = "#51677b"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10.8,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": MUTE,
        "ytick.color": MUTE,
        "axes.edgecolor": "#9daeb9",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "legend.frameon": False,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "axes.labelpad": 6,
    }
)


def sky(ax, x, y, err, model, truth, limit, mode):
    a = np.linspace(-limit, limit)
    ax.axhline(
        0,
        c=TEAL if mode else MUTE,
        lw=2 if mode else 1,
        ls="-" if mode else "--",
        label=truth,
    )
    ax.plot(
        a, a, color=RED if mode else TEAL, lw=1.9, ls="--" if mode else "-", label=model
    )
    ax.errorbar(
        x,
        y,
        err,
        color=BLUE,
        fmt="o",
        ms=4.6,
        mec="white",
        mew=0.55,
        ecolor="#9cb6c6",
        lw=0.7,
    )
    ax.set(xlim=(-limit, limit), ylim=(-limit, limit))
    ax.set_ylabel("Measured shift  (mas)")
    ax.legend(loc="lower right", fontsize=9.6, handlelength=2.7)
    ax.set_xlabel(
        ("Required" if mode else "Predicted") + " shift along Gaia’s scan  (mas)"
    )


def ellipse(ax):
    ins = ax.inset_axes([0.038, 0.665, 0.292, 0.30])
    ins.axis("off")
    ins.set_aspect("equal")
    points = orbit(NSS[2] + np.linspace(0, NSS[0], 501))
    for k, g in enumerate([points[:, 2] < 0, points[:, 2] >= 0]):
        ins.plot(
            *np.where(g[None, :], points[:, :2].T, np.nan), color=[TEAL, INK][k], lw=2
        )
    ins.plot(0, 0, marker="+", mew=1.6, ms=8, color=RED)
    ins.plot(points[0, 0], points[0, 1], "o", color=TEAL, ms=5)
    ins.set_xlim(0.185, -0.28)
    ins.set_ylim(-0.135, 0.23)
    ins.text(-0.05, 0.185, "615.8 d on the sky", ha="center", fontsize=9.1)
    ins.text(-0.05, -0.128, "E ←     N ↑", ha="center", fontsize=8.3, color=MUTE)


def predicted_clock(t, params, dense):
    x = np.vander((t - 700) / 700, 3)
    b = np.linalg.lstsq(x, ltte(t, params), rcond=None)[0]
    return ltte(dense, params) - np.polyval(b, (dense - 700) / 700)


def early(ax):
    k = curve()
    t = k.t.to_numpy()
    xx = np.linspace(t.min(), t.max(), 480)
    year = lambda x: 2009 + (x + 165) / 365.25
    y = predicted_clock(t, NSS, xx)
    curves = np.array([predicted_clock(t, q, xx) for q in nss_draws(512)])
    lo, hi = np.percentile(curves, [2.5, 97.5], axis=0)
    ax.axhline(0, color=MUTE, lw=1, alpha=0.7)
    for j, key in enumerate(["s2", "s6"]):
        r = timed(t, k[key].to_numpy())
        ax.errorbar(
            year(t),
            r["y"],
            timing_scatter(r),
            fmt=["o", "^"][j],
            ms=[4.8, 4.0][j],
            color=[BLUE, INK][j],
            mec="white",
            mew=0.45,
            alpha=0.76,
            ecolor=["#aac4d1", "#84929a"][j],
            lw=0.64,
            label=["Kepler · twice per orbit", "Sixth harmonic · same light"][j],
        )
    for s, col, st in [(1, TEAL, "-"), (-1, RED, "--")]:
        ax.fill_between(year(xx), s * lo, s * hi, color=col, alpha=0.13, lw=0)
        ax.plot(
            year(xx),
            s * y,
            lw=2.15,
            ls=st,
            c=col,
            label="Gaia prediction" if s == 1 else "Opposite orientation",
        )
    ax.set(
        ylim=(-4.4, 6.6),
        ylabel="Eclipse delay after removing slow drift  (min)",
        xlabel="Year of Kepler observations",
        xticks=range(2009, 2014),
        xlim=(2008.98, 2013.55),
    )
    ax.legend(loc="upper left", ncol=2, fontsize=9.2, columnspacing=1.5)


def late(ax):
    s, pairs = recent()
    t = s.t.to_numpy()
    year = lambda x: 2009 + (x + 165) / 365.25
    xx = np.linspace(3450, 5680, 350)
    v = predicted(xx)
    a = methods(xx) - v
    ax.fill_between(
        year(xx),
        a.min(axis=0),
        a.max(axis=0),
        color="#ddd5c8",
        label="Five historical timing methods",
    )
    l, h = np.percentile(band(xx, spread()), [2.5, 97.5], axis=0) - v
    ax.fill_between(
        year(xx),
        l,
        h,
        color="#e1956e",
        alpha=0.65,
        label="2019 method · year resampling",
    )
    ax.axhline(0, color=RED, lw=1.7, label="2019 prediction")
    w = s[["s2", "s4", "s6", "primary", "secondary"]].to_numpy()
    yr = year(t)
    for j in range(5):
        sl = slice(2 * j, 2 * j + 2)
        delta = w[sl] - predicted(t[sl])[:, None]
        avg = delta[:, 0].mean()
        ax.errorbar(
            yr[sl].mean(),
            avg,
            [[avg - delta.min()], [delta.max() - avg]],
            fmt="o",
            color=BLUE,
            ms=6.8,
            mec="white",
            mew=0.8,
            capsize=4,
            lw=1.6,
            label="TESS · sector pairs" if not j else None,
        )
        ax.annotate(
            f"{avg:.1f}",
            (yr[sl].mean(), avg),
            xytext=(-9, -4),
            textcoords="offset points",
            ha="right",
            color=BLUE,
            weight="bold",
            fontsize=10,
        )
    ax.set(
        ylim=(-63, 20),
        xlim=(2018.85, 2025),
        xlabel="Year of TESS observations",
        ylabel="Observed minus predicted time  (min)",
    )
    ax.legend(loc="lower left", fontsize=9.6)


def main():
    fig, axes = plt.subplots(2, 2, figsize=(15.1, 10.6))
    fig.subplots_adjust(
        left=0.079, right=0.975, bottom=0.115, top=0.845, hspace=0.46, wspace=0.245
    )
    fig.text(
        0.054,
        0.951,
        "KIC 9832227    /    One minute of travel time, a much larger drift",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.055,
        0.913,
        "The short orbit predicts a small oscillation in earlier eclipses. A proposed 13½-year orbit fits neither the sky motion nor the later eclipse times.",
        fontsize=12.2,
        color=MUTE,
    )
    d = visits(load("target"))
    x = plate(d)[:, :4]
    y = remove(x, d.al.to_numpy() - NSS[-1] * d.par.to_numpy())
    sky(
        axes[0, 0],
        remove(x, skyproject(d)),
        y,
        d.err,
        "Gaia 615.8 d orbit",
        "No orbit",
        0.32,
        False,
    )
    ellipse(axes[0, 0])
    early(axes[0, 1])
    a = score(d, extra=nuisance(d))
    sky(
        axes[1, 0],
        a["expected"],
        a["free"],
        d.err,
        "13½ years · best geometry",
        "No extra motion",
        0.45,
        True,
    )
    late(axes[1, 1])
    titles = [
        "The binary moves on the sky",
        "The direction matters to Kepler",
        "The extra wobble is missing",
        "The eclipses run early",
    ]
    for i, (ax, title) in enumerate(zip(axes.flat, titles)):
        ax.set_title(
            chr(65 + i) + "    " + title, loc="left", pad=13, fontsize=14, weight="bold"
        )
        ax.grid(axis="y", alpha=0.18, color="#97a8b2", lw=0.7)
        ax.set_axisbelow(True)
    fig.text(
        0.055,
        0.044,
        "A, C   Each dot is one Gaia visit. Bars show within-visit uncertainty. C removes motion that could be absorbed by parallax and the short orbit.",
        color=MUTE,
        fontsize=10,
    )
    fig.text(
        0.055,
        0.022,
        "B   Bars show the measured scatter per 24-day window. Shading spans 95% of orbit draws.      D   Bars span both sectors and five timing estimates.",
        color=MUTE,
        fontsize=10,
    )
    fig.savefig(ROOT / "clock.png", dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
