"""One diagram and three evidence panels. No survey pixels in the drawing."""

import json
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from archive import HERE, J, gaia, panstarrs
from clock import MID, SPAN, F, lock
from compare import sample, simulation
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib.path import Path
from predict import forecasts, prepare, projection, visits
from profiles import observations

INK, GRAY, GRID = "#172c41", "#445b6b", "#dce4e8"
BLUE, RUST, PLUM = "#007e82", "#bf521d", "#7a57a0"
LIGHT = "#e8f4f3"
plt.rcParams.update(
    {
        "font.size": 10.7,
        "text.color": INK,
        "axes.labelcolor": GRAY,
        "axes.edgecolor": GRID,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.family": "DejaVu Sans",
        "axes.axisbelow": True,
    }
)


def name(ax, title, sub):
    ax.text(0, 1.17, title, transform=ax.transAxes, fontsize=14.2, weight="bold")
    ax.text(0, 1.055, sub, transform=ax.transAxes, fontsize=10.6, color=GRAY)


def drawing(ax):
    ax.set_xlim(-1.07, 1.31)
    ax.set_ybound(-0.61, 0.61)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_axis_off()
    # Face-on diagram of the published interpretation, not a fitted image.
    a, b = -0.40, 0.60
    for rad in np.linspace(0.40, 0.05, 96):
        color = plt.cm.GnBu(0.23 + 0.63 * (1 - rad / 0.4))
        ax.add_patch(Circle((a, 0.045), rad, color=color, lw=0))
    for rad in [0.18, 0.26, 0.34]:
        ax.add_patch(Circle((a, 0.045), rad, fill=False, color="white", lw=0.8, alpha=0.55))
    ax.add_patch(Circle((a, 0.045), 0.038, fc="#fff9d9", ec="white", lw=1))
    ax.add_patch(Circle((b, 0.045), 0.18, fc="#f0bd74", ec="#ae6022", lw=0.8))
    curve = Path(
        [(0.45, 0.045), (0.27, 0.045), (0.10, -0.02), (-0.05, -0.13)],
        [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4],
    )
    ax.add_patch(FancyArrowPatch(path=curve, color=RUST, arrowstyle="-|>", mutation_scale=12, lw=2))
    ax.annotate(
        "White dwarf",
        (a, 0.045),
        (-0.99, 0.47),
        fontsize=10.8,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=INK, lw=0.8),
    )
    ax.annotate(
        "Hot disk",
        (-0.16, 0.26),
        (0.04, 0.42),
        fontsize=10.5,
        arrowprops=dict(arrowstyle="-", color=GRAY, lw=0.8),
    )
    ax.annotate(
        "Donor",
        (b, 0.19),
        (0.76, 0.31),
        fontsize=10.8,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=INK, lw=0.8),
    )
    ax.text(0.25, -0.15, "Helium flow", fontsize=10, color=RUST, ha="center", va="top")
    ax.annotate("", (a, -0.425), (b, -0.425), arrowprops=dict(arrowstyle="|-|", color=GRAY, lw=0.9))
    ax.text(
        0.10,
        -0.485,
        "About 200,000 km in one possible orbit",
        ha="center",
        va="top",
        fontsize=10.1,
        color=GRAY,
    )


def demean(d, series, groups=None, keep=None):
    if keep is None:
        keep = np.ones(len(d["t"]), bool)
    if groups is None:
        groups = d["zero"]
    v = series.copy()
    w = 1 / d["e"] ** 2
    for u in np.unique(groups):
        m = groups == u
        k = m & keep
        if any(k):
            v[..., m] -= np.sum(series[..., k] * w[k], axis=-1, keepdims=True) / np.sum(w[k])
    return v


def mean_and_error(d, bins, groups):
    w = 1 / d["e"] ** 2
    y = demean(d, d["y"], groups)
    season = np.floor((d["t"] + 150) / 365.25)
    out = []
    for idx in bins:
        mean = np.average(y[idx], weights=w[idx])
        errors = [1 / np.sqrt(w[idx].sum())]
        for block in (d["group"], season):
            # Delete each group, including its contribution to every
            # baseline. Evaluate the exact omission sums in one batch.
            iz, ib = [np.unique(v, return_inverse=True)[1] for v in (groups, block)]
            nz, nb = iz.max() + 1, ib.max() + 1

            def left(z):
                total = np.bincount(iz, weights=z, minlength=nz)
                gone = np.bincount(ib * nz + iz, weights=z, minlength=nb * nz)
                return total[None, :] - gone.reshape(nb, nz)

            sub = np.zeros_like(w)
            sub[idx] = w[idx]
            base = left(w * d["y"]) / np.maximum(left(w), 1.0e-8)
            num = np.sum(left(sub * d["y"]) - left(sub) * base, axis=1)
            den = left(sub).sum(axis=1)
            values = num[den > 1.0e-8] / den[den > 1.0e-8]
            if len(values) >= 3:
                errors.append(np.std(values) * np.sqrt(len(values) - 1))
        out.append((100 * mean, 100 * max(errors)))
    return np.array(out).T


def training_bins():
    m = lock()["clean_quadratic"]
    d = observations()
    d = d[d.band < 3]
    t = d.time.to_numpy()
    x = (t - MID) / SPAN
    phase = ((t - MID) * F + m["df"] * x + m["q"] * x * x - 0.7298) % 1.0
    phase = (phase + 0.25) % 1 - 0.25
    grid = np.arange(-0.25, 0.751, 0.04)
    bins = [np.flatnonzero((phase >= a) & (phase < b)) for a, b in zip(grid[:-1], grid[1:])]
    obs = dict(t=t, y=d.y.to_numpy(), e=d.err.to_numpy(), group=np.floor(t - 0.8))
    mean, err = mean_and_error(obs, bins, d.base.to_numpy())
    return dict(mean=mean, err=err, phase=grid[:-1]+0.02)


def training(ax, m, data):
    mean, err = data["mean"], data["err"]
    u = np.linspace(-0.25, 0.75, 480)
    cc, ss = np.split(np.asarray(m["coef"]), 2)
    v = np.exp(2j * np.pi * (u + 0.7298)[:, None] * np.arange(1, 5)) * (cc - 1j * ss)
    ax.axhline(0, color=GRID)
    ax.plot(u * 28.56, v.real.sum(1) * 100, color=BLUE, lw=2.5, label="28.56 min")
    ax.plot(
        u * 28.56, v[:, 1::2].real.sum(1) * 100, color=RUST, ls="--", lw=1.7, label="14.28 min only"
    )
    ax.errorbar(
        28.56 * np.array(data["phase"]),
        mean,
        yerr=err,
        fmt="o",
        ms=4.5,
        c=INK,
        markeredgecolor="white",
        markeredgewidth=0.5,
        lw=1.1,
        capsize=2,
    )
    ax.set(
        xlim=(-7.14, 21.42),
        ylim=(-14, 12),
        xticks=[-7, 0, 7, 14, 21],
        xlabel="Minutes from the deeper minimum",
        ylabel="Brightness change (%)",
    )
    ax.legend(frameon=False, loc="lower right", fontsize=9.4)
    ax.grid(axis="y", lw=0.65, color=GRID)


def validation_bins(models):
    panels = []
    data = sample()
    v = visits(gaia(), True)
    early = v["mid"] < models["clean_linear"]["start"]
    x = prepare(panstarrs(), True)
    ps = forecasts(x, models)
    names = ["clean_quadratic", "clean_linear", "clean_break"]
    rng = np.random.default_rng(7255)
    curves = []
    for key, mode in zip(names, ["smooth", "constant", "break"]):
        mu = [projection(v, models[key]).real.sum(1)[early], ps[key].real.sum(1)]
        u = simulation(mode, models[key], data, 2048, rng)
        curves.append((mu, np.split(u, [sum(early)], axis=1)))
    for j, d in enumerate(data):
        zero = np.zeros(len(d["t"])) if j == 0 else d["zero"]
        score = demean(d, curves[0][0][j], zero)
        bins = np.array_split(np.argsort(score), 6)
        pos = np.arange(6)
        mean, err = mean_and_error(d, bins, zero)
        fits = []
        for i, ((mu, draw), color, ls) in enumerate(
            zip(curves, [BLUE, RUST, PLUM], ["-", "--", ":"])
        ):

            def means(y):
                z = demean(d, y, zero)
                return 100 * np.array(
                    [np.average(z[..., k], axis=-1, weights=1 / d["e"][k] ** 2) for k in bins]
                )

            y = means(mu[j])
            lo, hi = np.percentile(means(draw[j]), [16, 84], axis=1)
            fits.append([y, lo, hi])
        panels.append(dict(mean=mean, err=err, curves=fits))
    return panels


def checks(axes, panels):
    for ax, data in zip(axes, panels, strict=True):
        pos = np.arange(6)
        mean, err = data["mean"], data["err"]
        for i, ((y, lo, hi), color, ls) in enumerate(
            zip(data["curves"], [BLUE, RUST, PLUM], ["-", "--", ":"], strict=True)
        ):
            ax.fill_between(pos, lo, hi, color=color, alpha=0.10, lw=0)
            ax.plot(pos, y, color=color, ls=ls, lw=2 if i == 0 else 1.8)
        ax.errorbar(
            pos,
            mean,
            yerr=err,
            fmt="o",
            color=INK,
            ms=6,
            markeredgecolor="white",
            markeredgewidth=0.7,
            capsize=3,
            lw=1.5,
            zorder=5,
        )
        ax.set(
            xlim=(-0.32, 5.32),
            xticks=[0, 5],
            xticklabels=["Faintest", "Brightest"],
            xlabel="Predicted brightness with a lengthening cycle",
            ylabel="Brightness change (%)",
            ylim=(-20, 20),
            yticks=np.arange(-20, 21, 10),
        )

        ax.grid(axis="y", color=GRID, lw=0.75)
        ax.axhline(0, color=GRAY, lw=0.65, alpha=0.65)


def seasons():
    """Retrospective local phase delays against a constant clock and fixed shape."""
    m = lock()["clean_quadratic"]
    z = observations()
    z = z[z.band < 3]
    h = np.arange(1, 5)
    c, s = np.split(np.asarray(m["coef"]), 2)
    # Keep the deeper minimum on the adopted branch. Each night supplies a
    # complete loss curve so deletions preserve all points within that night.
    shift = np.arange(-360., 361.)
    basis = np.exp(-2j * np.pi * h[:, None] * shift * F / 86400.)
    rows = []
    for year, d in z.groupby("year"):
        t = d.time.to_numpy()
        w = d.err.to_numpy() ** -2
        v = np.exp(2j*np.pi*(t[:, None]-MID)*F*h) * (c-1j*s)
        v *= np.sinc(d.exp.to_numpy()[:, None]*F*h/86400)
        residual = d.y.to_numpy()[:, None] - (v @ basis).real
        night, inv = np.unique(np.floor(t-0.8), return_inverse=True)
        # Profile the offset for every source ID again after each deletion.
        loss = np.zeros((len(night)+1, len(shift)))
        for group in np.unique(d.base):
            use = d.base.to_numpy() == group
            def totals(a):
                bins = np.zeros((len(night), a.shape[1]))
                np.add.at(bins, inv[use], a)
                return bins.sum(0) - np.vstack([np.zeros(a.shape[1]), bins])
            wt = w[use, None]
            r = residual[use]
            loss += totals(wt*r*r) - totals(wt*r)**2 / np.maximum(totals(wt), 1e-10)
        idx = loss.argmin(1)
        assert np.all((idx > 0) & (idx < len(shift)-1))
        a, b, e = (loss[np.arange(len(idx)), idx+j] for j in (-1, 0, 1))
        curv = a + e - 2*b
        delay = shift[idx] + (a-e)/(2*curv)
        jk = np.std(delay[1:]) * np.sqrt(len(night)-1)
        rows.append(dict(day=np.average(t, weights=w), count=len(t), nights=len(night),
                         oc_s=delay[0], formal_s=np.sqrt(2/curv[0]), jack_s=jk))
    return rows


def timing(ax, rows, m):
    t = np.array([r["day"] for r in rows])
    assert sum(r["count"] for r in rows) == 3471 and len(t) == 8
    err = [max(r["formal_s"], r["jack_s"]) for r in rows]
    assert np.all(np.isfinite(err)) and min(err) > 0
    def year(u):
        return 2020 + (u + 151) / 365.25
    grid = np.linspace(m["start"], m["stop"], 400)
    x = (grid-MID)/SPAN
    def lag(fit):
        return -(fit["df"]*x + fit["q"]*x*x)*86400/F
    curves = np.array([lag(v) for v in m["jack"]])
    spread = curves.std(0) * np.sqrt(len(curves)-1)
    ax.fill_between(year(grid), lag(m)-spread, lag(m)+spread, color=BLUE, alpha=.15)
    ax.plot(year(grid), lag(m), color=BLUE, lw=2, label="ZTF quadratic fit")
    ax.axhline(0, ls="--", color=RUST, lw=1.7, label="Steady reference")
    ax.errorbar(year(t), [r["oc_s"] for r in rows], yerr=err, fmt="o", capsize=3, color=INK)
    ax.set(xlabel="Year", ylabel="O−C (seconds)")
    ax.legend(loc="upper center", ncol=2, fontsize=9, frameon=False)


def run(offline=False):
    models = lock()
    if offline:
        data = json.loads((HERE / "timing.json").read_text())
    else:
        data = dict(training=training_bins(), panels=validation_bins(models), seasons=seasons())
        (J / "timing.json").write_text(json.dumps(data, default=lambda v: v.tolist(),
                                                allow_nan=False, indent=2)+"\n")
    for row in data["panels"] + [data["training"]]:
        assert len(row["mean"]) == len(row["err"]) and min(row["err"]) > 0
    fig = plt.figure(figsize=(13, 13.1), facecolor="white")
    fig.text(
        0.063,
        0.953,
        "A probable change in the light cycle of ZTF J2228+4949",
        weight="bold",
        fontsize=21,
    )
    fig.text(
        0.064,
        0.917,
        "Gaia supports a changing cycle. Pan-STARRS falls short of the test for steady lengthening. Gas could shift the dips.",
        fontsize=12,
        color=GRAY,
    )
    ax = [fig.add_axes([x, y, 0.385, 0.170]) for y in (0.659, 0.371) for x in (0.086, 0.575)]
    name(ax[0], "A helium-fed white dwarf", "Illustration with assumed masses of 0.8 and 0.05 Suns")
    name(ax[1], "Two unequal dips per cycle", "ZTF  ·  2018–2025  ·  3,471 measurements")
    drawing(ax[0])
    training(ax[1], models["clean_quadratic"], data["training"])
    name(ax[2], "Gaia passes the primary test", "2014–2018  ·  71 visits before the first ZTF point")
    name(ax[3], "Pan-STARRS misses the threshold", "2010–2014  ·  56 measurements on 28 nights")
    checks(ax[2:], data["panels"])
    residual = fig.add_axes([0.09, 0.081, 0.865, 0.139])
    name(residual, "Seasonal delay of the deeper minimum", "ZTF only  ·  positive means late  ·  fixed waveform, same photons as the fit")
    timing(residual, data["seasons"], models["clean_quadratic"])
    key = [
        Line2D([], [], color=INK, marker="o", lw=0, label="Observed mean"),
        Line2D([], [], color=BLUE, lw=2.5, label="Lengthening cycle"),
        Line2D([], [], color=RUST, lw=2, ls="--", label="Constant cycle"),
        Line2D([], [], color=PLUM, lw=2, ls=":", label="One change of period"),
    ]
    fig.legend(
        handles=key,
        ncol=4,
        loc="lower center",
        bbox_to_anchor=(0.51, 0.289),
        frameon=False,
        fontsize=11.5,
        handlelength=2.5,
    )
    fig.text(
        0.063,
        0.276,
        "Middle panels group observations by what ZTF predicted at those times. All three forecasts use the same groups.",
        color=GRAY,
        fontsize=10.8,
    )
    fig.text(
        0.063,
        0.014,
        "Middle bands show the central 68% of forecasts. Timing uses the larger of fit and night-deletion errors. Shading shows year-deletion scatter.",
        color=GRAY,
        fontsize=10.8,
    )
    fig.savefig((HERE if offline else J) / "timing.png", dpi=165)
    if not offline:
        fig.savefig(J / "preview.png", dpi=102)
    plt.close(fig)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true",
                        help="refit archive rows and save new binned results in the cache")
    run(offline=not parser.parse_args().archive)
