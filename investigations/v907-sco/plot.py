"""Show the full experiment, including the gaps nearest the maximum."""

import datetime as dt

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from assess import variables
from matplotlib.lines import Line2D
from orbits import centers, fit, reflex

navy = "#122b49"
muted = "#485e73"
teal = "#007967"
blue = "#205392"
orange = "#b64019"
purple = "#7b539f"


def label(ax, s):
    ax.set_title(s, loc="left", pad=11, weight="bold", color=navy, fontsize=12.5)


def project(v, t):
    # Show all predicted eclipses between the first and last usable center.
    # Fit the nuisance trend ONLY on the accepted sample for each model.
    import json
    from pathlib import Path

    forecasts = json.loads(Path("forecast.json").read_text())
    A = variables(v)[:, :4]
    w = v[:, 19, None] ** -1
    curves = []
    for name in forecasts:
        f = np.array(forecasts[name]["cycles"])
        ix = (v[:, 1] - f[0, 0]).astype(int)
        j = (t[:, 1] - f[0, 0]).astype(int)
        for z in [f[:, 3], f[:, 2] + f[:, 3]] if name == "Joint" else [f[:, 2] + f[:, 3]]:
            beta = np.linalg.lstsq(w * A, w[:, 0] * z[ix], rcond=None)[0]
            curves.append(z[j] - variables(t)[:, :4] @ beta)
    return np.array(curves)


def profile(ax, tbl, raw):
    for s, c, year in [(39, muted, 2021), (66, purple, 2023), (92, teal, 2025)]:
        a = raw[f"v{s}"]
        h = tbl[(tbl[:, 0] == s) & (tbl[:, 1] % 2 == 0) & (tbl[:, 12] == 1)]
        # One actual eclipse of median depth among the selected primaries.
        row = h[np.argsort(h[:, 6])[len(h) // 2]]
        time = (a[0] - row[20]) * 24
        keep = (a[7] == 0) & (abs(time) < 6.8)
        outer = keep & (abs(time) > 4.9)
        base = np.polyval(np.polyfit(time[outer], a[1, outer], 1), time[keep])
        ax.plot(time[keep], a[1, keep] / base * 100, ".", ms=2.8, color=c, label=f"{year}   S{s}")
    ax.set(
        xlim=(-6.9, 6.9),
        ylim=(74, 102),
        yticks=[75, 80, 85, 90, 95, 100],
        xticks=[-6, -3, 0, 3, 6],
        xlabel="Hours from mid-eclipse",
        ylabel="Light remaining (%)",
    )
    ax.legend(loc="lower left", fontsize=8.6, handlelength=0.8, markerscale=2.8, handletextpad=0.3)


def render(path, photo, raw, table, rv, models):
    mpl.rcParams.update(
        {
            "font.size": 10.5,
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#adc1cb",
            "axes.labelcolor": navy,
            "text.color": navy,
            "xtick.color": muted,
            "ytick.color": muted,
            "legend.frameon": False,
            "axes.axisbelow": True,
        }
    )
    fig = plt.figure(figsize=(13, 10.5))
    fig.text(
        0.074,
        0.955,
        "V907 Sco   /   The changing pace of two stars’ eclipses",
        fontsize=22,
        weight="bold",
    )
    fig.text(
        0.075,
        0.922,
        "Both eclipses run late, then early. The probable cause is a third star’s gravity, as predicted from spectra.",
        fontsize=13,
        color=muted,
    )
    a, b, c, oc, res = [
        fig.add_axes(bounds)
        for bounds in [
            [0.075, 0.635, 0.353, 0.213],
            [0.497, 0.635, 0.235, 0.213],
            [0.779, 0.635, 0.181, 0.213],
            [0.075, 0.294, 0.885, 0.232],
            [0.075, 0.119, 0.885, 0.131],
        ]
    ]
    for ax in [a, b, oc, res]:
        ax.grid(axis="y", color="#e0e9ec", lw=0.8)
    label(a, "A   The pair’s motion")
    t, inst, y, var, use = centers(rv)
    x, _ = fit(rv)
    phase = ((t - x[1]) / x[0] + 0.5) % 1 - 0.5
    th = np.linspace(-0.5, 0.5, 500)
    a.plot(th, reflex(x[1] + th * x[0], x)[0], color=teal, lw=2)
    for i, col, marker, name in [(0, blue, "o", "CHIRON · 64"), (1, orange, "s", "Gaia · 26")]:
        m = (inst == i) & use
        a.errorbar(
            phase[m],
            y[m] - x[5 + i],
            yerr=np.sqrt(var[m] + [0.4, 1][i] ** 2),
            fmt=marker,
            ms=4,
            mew=0.45,
            mec="white",
            color=col,
            elinewidth=1,
            label=name,
        )
    a.set(
        xlim=(-0.53, 0.53),
        xlabel="Outer cycle from closest approach",
        ylabel="Velocity (km/s)",
        ylim=(-25, 14),
    )
    a.legend(loc="lower left", fontsize=9, handlelength=1, handletextpad=0.35)
    label(b, "B   Deepening eclipses")
    profile(b, table, raw)
    label(c, "C   TESS field · S92")
    im = photo["image92"]
    st = photo["stars92"]
    c.imshow(np.arcsinh(im[0] / 90), origin="lower", cmap="magma", interpolation="nearest")
    c.contour(im[1] / np.max(im[1]), levels=[0.08, 0.36, 0.78], colors="#6dffdc", linewidths=1.45)
    c.plot(*st[0, :2], "+", color="white", ms=11, mew=1.7)
    c.text(0.055, 0.9, "+  V907 Sco", transform=c.transAxes, color="white", weight="bold")
    c.text(
        0.055,
        0.056,
        "Contours show lost light",
        color="#91ffe2",
        fontsize=9.2,
        transform=c.transAxes,
    )
    c.set(xticks=[], yticks=[])
    v = table[(table[:, 0] >= 91) & (table[:, 12] == 1)]
    from eclipses import P, T

    k = np.arange(v[0, 1], v[-1, 1] + 1)
    z = np.column_stack([k * 0, k, T + k * P / 2])
    curves = project(v, z)
    np.testing.assert_allclose(curves[:, np.isin(k, v[:, 1])].T, v[:, 22:26], atol=0.00002)
    for ax in (oc, res):
        ax.axhline(0, lw=0.85, color="#97adba")
        ax.axvspan(60802.86, 60829.75, color="#f0f5f8", zorder=-5)
        for j in table[(table[:, 0] >= 91) & (table[:, 12] != 1), 2].tolist() + [T + 763 * P / 2]:
            ax.axvline(j, color="#cad4dc", lw=0.85, zorder=-2)
        ax.set_xlim(60774.9, 60855.6)
    fig.text(
        0.075, 0.564, "D   Eclipse timing after fitting a line to each eclipse type", fontsize=13, weight="bold"
    )
    handles = []
    for idx, col, ls, name in [
        (1, teal, "-", "Joint + gravity"),
        (0, "#596570", "--", "Travel only"),
        (2, purple, ":", "Gaia + gravity"),
        (3, "#bd7f20", "-.", "2023 + gravity"),
    ]:
        lw = 2.1 if idx == 1 else 1.7
        for parity in (0, 1):
            m = k % 2 == parity
            oc.plot(z[m, 2], curves[idx, m], ls, color=col, lw=lw, alpha=0.88 if idx == 1 else 0.7)
        handles.append(Line2D([], [], color=col, lw=lw, ls=ls, label=name))
    for parity, col, mkr, name in [(0, blue, "o", "Primary"), (1, orange, "D", "Secondary")]:
        r = v[v[:, 1] % 2 == parity]
        for ax, u in [(oc, r[:, 21]), (res, (r[:, 21] - r[:, 23]) * 60)]:
            ax.errorbar(
                r[:, 2],
                u,
                yerr=r[:, 19] * (60 if ax == res else 1),
                fmt=mkr,
                color=col,
                lw=1.3,
                ms=6,
                capsize=2,
                mec="white",
                mew=0.75,
                zorder=5,
            )
        handles.append(Line2D([], [], color=col, marker=mkr, lw=0, label=name))
    oc.legend(
        handles=handles,
        loc="lower right",
        ncol=3,
        bbox_to_anchor=(1.01, 1.032),
        fontsize=9.5,
        columnspacing=1.3,
        handletextpad=0.5,
    )
    oc.set(ylim=(-5.4, 5.4), xticks=[], ylabel="Early  ←  minutes  →  late")
    for at, n in [(60788, "91"), (60816, "92"), (60842, "93")]:
        oc.text(at, 4.56, "Sector " + n, color=muted, fontsize=9, ha="center")
    res.set(ylim=(-78, 78), yticks=[-60, -30, 0, 30, 60], ylabel="Residual (s)")
    res.text(
        0.012,
        0.855,
        "E   Residuals from the joint gravity + travel forecast",
        transform=res.transAxes,
        weight="bold",
        fontsize=11,
    )
    res.text(
        0.986,
        0.855,
        f"Weighted RMS  {60 * np.sqrt(np.average((v[:,21]-v[:,23])**2, weights=v[:,19]**-2)):.1f} s",
        ha="right",
        transform=res.transAxes,
        weight="bold",
        color=teal,
        fontsize=11,
    )
    dates = np.arange(60776.5, 60855, 10)
    res.set_xticks(
        dates,
        [
            (dt.date(2000, 1, 1) + dt.timedelta(days=float(u - 51544.5))).strftime("%d %b")
            for u in dates
        ],
    )
    fig.text(
        0.075,
        0.059,
        "Each curve uses the same removal of a straight line per eclipse type. Thin vertical lines mark missed or rejected times.",
        fontsize=10.3,
        color=muted,
    )
    fig.text(
        0.075,
        0.035,
        "Bars include extraction sensitivity and a 15 s floor. Orbital parameters stay fixed. Only 31 of 42 windows passed, with a gap at the peak.",
        fontsize=10.3,
        color=muted,
    )
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    from pathlib import Path

    from verify import test_spectra, unpack

    p = np.load("photometry.npz")
    s = np.load("spec.npz")
    render(
        Path("timing.png"),
        p,
        unpack(p),
        np.genfromtxt("times.csv", delimiter=",", skip_header=1),
        s["rv"],
        test_spectra(s),
    )
