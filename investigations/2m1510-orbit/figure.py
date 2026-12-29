"""One evidence figure, built from the archived velocity-lag products and tables."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from orbit import PE, T0, fit, rv
from physics import nights
from scipy.optimize import least_squares
from verify import KECK, PRIOR, data

INK = "#142d41"
SEA = "#007974"
RUST = "#ba481d"
SKY = "#2865ae"
GRID = "#d9e2e7"


def figure(path):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 10,
            "axes.labelcolor": INK,
            "text.color": INK,
            "axes.edgecolor": "#a1b3bc",
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.axisbelow": True,
            "legend.frameon": False,
            "legend.fontsize": 9,
            "axes.titleweight": "bold",
            "axes.titlecolor": INK,
        }
    )
    fig, ax = plt.subplots(2, 2, figsize=(14, 9))
    fig.subplots_adjust(left=0.075, right=0.974, bottom=0.107, top=0.824, wspace=0.23, hspace=0.50)
    fig.text(0.075, 0.94, "Two brown dwarfs, one clock", fontsize=23, weight="bold")
    fig.text(
        0.075,
        0.897,
        "2M1510 AB    /    The eclipse period predicts the motion on all ten later nights. Slow orbital turning remains unresolved.",
        fontsize=12.5,
    )
    for b, title in zip(
        ax.flat,
        [
            "A    Two copies of the spectrum",
            "B    Which forecast worked in 2023?",
            "C    A second telescope checks the orbit",
            "D    Would a slow turn be visible?",
        ],
    ):
        b.set_title(title, loc="left", fontsize=13, pad=13)
        b.grid(axis="y", color=GRID, lw=0.7)
    d = data()
    a = ax[0, 0]
    z = np.load("correlations.npz")
    j = 19
    r = d.loc[j]
    assert "2019-05-28" in r.raw
    x = np.arange(-110, 111)
    y = z["xy"][j, 0].sum(0)
    ref = z["tt"][0].sum(0)
    y /= max(y)
    ref /= max(ref)
    use = abs(x - r.center) < 34
    a.plot(x[use] - r.center, y[use], color=INK, lw=2.8, label="UVES  •  28 May 2019")

    def curve(v, g, c, p):
        return g * np.interp(x - c + v / 2, x, ref) + p * np.interp(x - c - v / 2, x, ref)

    for v, col, ls, lab in [
        (r.split, SEA, "-", f"Remeasured   {r.split:.1f} km/s"),
        (PRIOR[np.argmin(abs(PRIOR[:, 0] - 58631)), 1], RUST, "--", "Published   3.1 km/s"),
    ]:

        def fun(b):
            return (curve(v, b[0], b[1], b[0] * b[2]) - y)[use]

        opt = min(
            [
                least_squares(
                    fun,
                    [0.65, r.center + dx, 1.0],
                    bounds=([0, r.center - 18, 0.6], [2, r.center + 18, 1 / 0.6]),
                )
                for dx in (-12, 0, 12)
            ],
            key=lambda q: q.cost,
        )
        g, c, p = opt.x
        a.plot(x[use] - r.center, curve(v, g, c, g * p)[use], ls, color=col, lw=1.9, label=lab)
    a.set(
        xlabel="Template shift from fitted midpoint (km/s)",
        ylabel="Relative match to Wolf 359",
        xlim=(-34, 34),
        ylim=(-0.49, 1.55),
    )
    a.legend(ncol=2, loc="upper left", columnspacing=1)
    b = ax[0, 1]
    test = d[d.start > 60000]
    f = json.loads(Path("forecast.json").read_text())["model"]
    t, y, s = nights(test)
    n = np.unique(test.night)
    proj = (n[:, None] == test.night.to_numpy()).astype(float)
    proj /= proj.sum(axis=1)[:, None]
    ix = np.arange(len(n))
    for key, color, dx, sym, label in [
        ("short", SEA, -0.22, "s", "20.8978 d"),
        ("long", RUST, 0.22, "^", "20.9075 d"),
    ]:
        mu = proj @ np.array(f[key]["forecast"])
        sig = np.sqrt(np.diag(proj @ np.array(f[key]["cov"]) @ proj.T))
        b.errorbar(
            ix + dx, mu, yerr=sig, fmt=sym, color=color, ms=6, lw=1.4, capsize=3, label=label
        )
    b.errorbar(ix, y, yerr=s, fmt="o", color=INK, ms=5, capsize=3, label="Measured")
    import datetime

    dates = [
        (datetime.date(1858, 11, 17) + datetime.timedelta(days=int(m))).strftime("%d %b")
        for m in test.groupby("night").start.min()
    ]
    b.set(
        xticks=ix,
        xticklabels=dates,
        ylabel="Velocity separation (km/s)",
        ylim=(0, 42),
        xlabel="First exposure of each night (UTC)",
    )
    b.tick_params(axis="x", labelrotation=35, labelsize=9)
    b.legend(ncol=3, loc="upper left", columnspacing=1.1)
    c = ax[1, 0]
    t, y, s = nights(d)
    u, g, jac = fit(t, y, s)
    phase = lambda t: ((t - T0) / u[0] + 0.2) % 1 - 0.2
    ph = np.linspace(-0.2, 0.8, 600)
    c.axvline(0, ymax=0.84, color="#768f9f", lw=1, ls=":")
    c.plot(ph, rv(T0 + ph * u[0], u), color=SEA, lw=2, label="UVES orbit")
    sign = np.sign(d.groupby("night").red_blue.mean().to_numpy() - 1)
    c.errorbar(phase(t), sign * y, s, fmt="o", color=INK, capsize=2, ms=4, label="UVES nights")
    k, v1, v2, s1, s2 = KECK.T
    c.errorbar(
        phase(k),
        v1 - v2,
        np.hypot(s1, s2),
        fmt="D",
        color=SKY,
        markerfacecolor="white",
        mew=1.6,
        ms=6,
        capsize=3,
        label="Keck infrared",
    )
    c.set(
        xlim=(-0.2, 0.8),
        ylim=(-42, 54),
        xlabel="Orbital phase from eclipse (UVES period)",
        ylabel="Signed velocity difference (km/s)",
    )
    c.legend(loc="upper left", ncol=3, columnspacing=1)
    a = ax[1, 1]
    for name, col, ls, lab in [
        ("split", INK, "-", "All bands"),
        ("red", RUST, "--", "Redder"),
        ("blue", SKY, ":", "Bluer"),
    ]:
        t, y, s = nights(d, name)

        def chi(rate):
            _, z, _ = fit(t, y, s, p=PE, anchor=True, rate=rate)
            return z @ z

        rates = np.linspace(-6000, 6000, 81)
        cost = np.array([chi(r) for r in rates]) - chi(None)
        a.plot(rates / 1000, cost, color=col, ls=ls, lw=2, label=lab)
    a.axvline(0, ymax=0.83, color=SEA, lw=1.6)
    a.axvspan(-0.469, -0.217, ymax=0.83, color=RUST, alpha=0.17)
    a.axvline(-0.343, ymax=0.83, color=RUST, lw=1.6, ls="--")
    a.text(-0.70, 3.32, "Baycroft\n−343 ± 126", ha="right", color=RUST, weight="bold")
    a.text(0.25, 3.32, "No turn", ha="left", color=SEA, weight="bold")
    a.set(
        xlim=(-6.05, 6.05),
        ylim=(-0.25, 8.7),
        xlabel="Apsidal motion (thousand arcsec per year)",
        ylabel="Fit penalty  Δχ²",
    )
    a.legend(loc="upper center", ncol=3)
    fig.text(
        0.075,
        0.026,
        "A  Template correlation, not flux.     B  Offsets separate symbols. Forecast bars show model error.     C  Signs from line strength.     D  Eclipse clock held fixed.",
        fontsize=9.5,
        color="#3f5769",
    )
    fig.savefig(path, dpi=165, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    figure("orbit.png")
