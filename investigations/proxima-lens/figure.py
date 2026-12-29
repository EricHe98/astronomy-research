"""Render the visit-level measurements and their competing explanations."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

from astropy.time import Time
import numpy as np
from motion import matrix, deflection
from verify import ROOT, SOURCE, S2, LENS, gaia_fit, run
from sphere import pf, JD0

INK = "#142D40"
BLUE = "#126695"
RED = "#AC441B"
TEAL = "#00776A"
DIM = "#536A76"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": INK,
        "axes.edgecolor": "#9DABB1",
        "axes.labelcolor": INK,
        "xtick.color": DIM,
        "ytick.color": DIM,
        "axes.titleweight": "bold",
        "legend.frameon": False,
        "legend.fontsize": 9,
        "mathtext.default": "regular",
    }
)


def title(ax, s):
    ax.set_title(s, loc="left", fontsize=12, pad=11)


def grid(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e5eaec", lw=0.8)


def main():
    data, d, v, a, b, g, alt, stress, results, e = run()
    fig = plt.figure(figsize=(12.6, 8.8))
    gs = fig.add_gridspec(
        2,
        2,
        left=0.079,
        right=0.97,
        bottom=0.10,
        top=0.85,
        wspace=0.28,
        hspace=0.43,
        width_ratios=[1.0, 1.18],
    )
    fig.text(
        0.035,
        0.946,
        "Proxima Centauri  /  The path behind the glare",
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.036,
        0.902,
        "Hubble and Gaia agree on the faint star’s drift. The smaller bend due to gravity is harder to isolate.",
        fontsize=12.5,
        color=DIM,
    )
    ax = fig.add_subplot(gs[0, 0])
    title(ax, "A    At closest Hubble approach")
    with np.load(SOURCE) as z:
        im = z["image"]
        mask = z["masked"]
        lens, star = z["locations"]
    ax.imshow(
        im, origin="lower", cmap="magma", vmin=2.25, vmax=5.2, interpolation="nearest"
    )
    ax.contour(mask, levels=[0.5], origin=None, colors=["#74fafa"], linewidths=0.8)
    ax.add_patch(Circle(star, 2.5, edgecolor="white", lw=1.3, fill=False))
    ax.annotate(
        "Predicted\nSource 2",
        xy=star + [-2, 0],
        xytext=(1.5, 35),
        color="white",
        fontsize=9,
        arrowprops={"color": "white", "arrowstyle": "-"},
    )
    ax.annotate(
        "Proxima",
        xy=lens + [-2, 0],
        xytext=(2, 18),
        color="white",
        fontsize=10,
        arrowprops={"color": "white", "arrowstyle": "-"},
    )
    ax.plot([2, 2 + 0.5 / 0.0396], [3, 3], color="white", lw=2)
    ax.text(2, 4.8, "0.5″", color="white")
    ax.text(
        45, 2.4, "Saturation", color="#74fafa", ha="right", fontsize=9, weight="bold"
    )
    ax.set(xticks=[], yticks=[], xlabel="20 Feb 2016  ·  all 5 cores masked")
    ax = fig.add_subplot(gs[0, 1])
    grid(ax)
    title(ax, "B    The faint star moves southwest")
    fixed = deflection(a, 0.12)
    sky = a[["east", "north"]].to_numpy() - fixed
    t = Time(a.mjd.values, format="mjd").jyear

    p = a[["pe", "pn"]].values
    w = data["gaia"]
    k, err, *_ = gaia_fit(w[w.sid == S2])
    for j, (col, lab, marker) in enumerate([(BLUE, "East", "o"), (TEAL, "North", "s")]):
        y = sky[:, j] - b[j] - p[:, j] * b[4]
        ax.errorbar(
            t,
            y,
            np.hypot(0.444, (t - 2017.5) * np.std(g[["de", "dn"]].values[:, j])),
            fmt=marker,
            color=col,
            mec="white",
            mew=0.6,
            ms=6,
            lw=1.4,
            zorder=4,
        )
        gridt = np.linspace(min(t) - 0.13, max(t) + 0.12, 200)
        h = gridt - 2017.5
        ax.plot(
            gridt,
            h * b[2 + j],
            color=col,
            lw=2,
            label=lab + "   " + f"{b[2+j]:.2f} mas/yr",
        )
        ax.plot(
            gridt,
            h * k[2 + j],
            color=INK,
            linestyle="--",
            lw=1.1,
            label="Gaia slopes" if j == 0 else None,
        )
        ax.fill_between(
            gridt,
            h * (k[2 + j] - err[j + 2]),
            h * (k[2 + j] + err[j + 2]),
            color=col,
            alpha=0.12,
        )
    ax.set(
        xlim=(2012.3, 2018.4),
        ylabel="Offset from mid-2017 (mas)",
        xlabel="Year   ·   Hubble visits beyond 2″",
    )
    ax.legend(loc="upper right")
    ax = fig.add_subplot(gs[1, 0])
    grid(ax)
    title(ax, "C    Detector bias can mimic annual motion")
    # Show one axis, with a common linear trend removed. Refit both offsets
    # and slopes for each counterfactual parallax in the full 2D model.
    x = matrix(a)
    zero = x[:, :4] @ b[:4]
    y = (sky.ravel() - zero)[1::2]
    gt = np.linspace(t.min(), t.max(), 600)
    pn = pf(Time(gt, format="jyear").jd - JD0)[:, 1]
    for par, color, ls, lab in [
        (b[4], BLUE, "-", "Source  %.2f mas" % b[4]),
        (
            data["stars"].set_index("source_id").loc[LENS].parallax - 764.08,
            RED,
            "--",
            "764.08 mas relative",
        ),
    ]:
        a4 = np.linalg.lstsq(x[:, :4], sky.ravel() - par * x[:, 4], rcond=None)[0]
        model = a4[1] - b[1] + (a4[3] - b[3]) * (gt - 2017.5) + par * pn
        ax.plot(gt, model, linestyle=ls, lw=1.6, color=color, label=lab)
    ax.errorbar(t, y, 0.444, fmt="o", color=INK, ms=4, lw=1, zorder=4)
    ax.set(
        xlim=(2012.3, 2018.4),
        ylim=(-4.6, 5.0),
        ylabel="North after linear drift (mas)",
        xlabel="Year   ·   free detector offset allows 1.28 ± 3.51 mas",
    )
    ax.legend(loc="upper center", ncol=2, handlelength=1.5, columnspacing=1.2)
    ax = fig.add_subplot(gs[1, 1])
    title(ax, "D    Does the bend give a stable mass?")
    keys = ["Table", "July time", "no July", "camera offsets"]
    labels = [
        "Printed dates",
        "ESO July time",
        "July omitted",
        "ESO + camera offsets",
        "Hubble, Aug 2015",
    ]
    vals = results.loc[keys]
    y = np.arange(4, -1, -1)
    ax.axvline(0, color="#9faeb3", lw=1)
    ax.axvline(0.12, color=TEAL, ls="--", lw=1.6)
    ax.text(0.128, 4.65, "0.12 solar masses", color=TEAL, fontsize=9)
    for i, (m, s) in enumerate(
        zip([*vals.scale, e.iloc[0].signed], [*vals.rescaled, e.iloc[0].width])
    ):
        col = TEAL if i == 4 else BLUE if i == 0 else RED
        ax.errorbar(m, y[i], xerr=s, color=col, fmt="o", ms=6, capsize=3, lw=1.7)
        ax.text(-0.59, y[i], labels[i], va="center", fontsize=9.5)
    ax.set(
        xlim=(-0.60, 0.33),
        ylim=(-0.6, 5.1),
        yticks=[],
        xticks=[-0.1, 0, 0.1, 0.2, 0.3],
        xlabel="Signed lens strength (solar-mass units)",
    )
    ax.spines["left"].set_visible(False)
    ax.axhline(0.5, c="#dfE6e9", lw=0.9)
    fig.text(
        0.036,
        0.024,
        "mas = milliarcsecond. D shows sensitivity to the fit, including unphysical negative values. The first four estimates reuse the same published positions.",
        color=DIM,
        fontsize=9.5,
    )
    fig.savefig(ROOT / "lens.png", dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
