"""Evidence panels. Use the checked forecasts directly, including the weak fits in the ledger."""

import numpy as np
from compare import fit_stats, pool
from dynamics import catalog, masses
from sky import D, basis, setup
from velocities import REF, ellipse, velocity


def draw(path, data, pred):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink = "#152e45"
    teal = "#087c79"
    red = "#b44829"
    muted = "#50677a"
    pale = "#dce6ec"
    plt.rcParams.update(
        {
            "font.size": 10,
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.edgecolor": pale,
            "axes.labelcolor": ink,
            "ytick.color": ink,
            "xtick.color": muted,
            "text.color": ink,
            "axes.axisbelow": True,
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.5))
    fig.subplots_adjust(left=0.088, right=0.964, bottom=0.106, top=0.835, hspace=0.61, wspace=0.27)
    fig.text(
        0.045, 0.943, "What is pulling on the blue stragglers in NGC 188?", size=21, weight="bold"
    )
    fig.text(
        0.045,
        0.902,
        "The wobble predicts the speed of five stars. Two carry most of the weight. A sixth orbit turned up in the comparison sample.",
        size=11,
        color=muted,
    )
    for ax, title in zip(
        axes.flat,
        [
            "A    WOCS 4970  ·  Gaia sees the wobble",
            "B    How much of the motion survives?",
            "C    The mass depends on the visible star",
            "D    WOCS 4535  ·  a surprise among controls",
        ],
    ):
        ax.set_title(title, loc="left", weight="bold", fontsize=12, pad=27)
        ax.tick_params(length=0, pad=6)

    def note(ax, text):
        ax.text(0, 1.038, text, transform=ax.transAxes, color=muted, fontsize=9.5)

    a, b, c, d = axes.flat
    # Project the scans that measure the major coordinate well. Remove the
    # fitted nuisance terms and minor coordinate. No binning or clipping.
    k = 4970
    x = np.array(data[k]["al"])
    f = pred[k]
    z = f["z"][0]
    cc = f["c"][0]
    t, n, h, s, q, r = setup(x)
    B = basis(x, z)
    A = B[:, :2] + cc * B[:, 2:]
    B = A - q @ (q.T @ A)
    w = np.linalg.lstsq(B, r, rcond=None)[0]
    scale = np.linalg.norm(w)
    cos = np.c_[n, h] @ w / scale
    use = abs(cos) > 0.45
    obs = scale * ellipse(t, z)[0] + (r - B @ w) * s / np.where(use, cos, 1)
    u = np.linspace(0, 1, 361)
    phase = ((t - REF) / z[0]) % 1
    a.grid(axis="y", color=pale)
    a.errorbar(
        phase[use],
        obs[use],
        yerr=s[use] / abs(cos[use]),
        fmt="o",
        mfc="white",
        mec=ink,
        mew=1,
        ms=4.7,
        ecolor="#8fa5b7",
        lw=0.9,
    )
    dark = scale * z[5] / f["K"][0] * ellipse(REF + z[0] * u, z)[0]
    a.plot(u, dark, color=teal, lw=2.4, label="Little extra light")
    a.plot(u, 0.7 * dark, color=red, ls="--", lw=2, label="30% smaller orbit")
    note(
        a,
        f"{sum(use)} of {len(t)} scans with good projection  ·  fitted tilt and sky motion removed",
    )
    a.set(
        xlim=(-0.02, 1.02),
        xlabel="Cycle from reference date  ·  1,003 days",
        ylabel="Projected motion (mas)",
    )
    a.legend(loc="lower center", ncol=2, frameon=True, fontsize=9, edgecolor="none", framealpha=0.9)
    order = [4348, 4581, 4970, 5434, 8104]
    for ax in [b, c]:
        ax.set_yticks(range(5), list(map(str, order)))
        ax.set_ylabel("WOCS star")
        ax.grid(axis="x", color=pale)
    for j, k in enumerate(order):
        f = pred[k]
        row = data[k]
        z = f["z"][0]
        mf, m, R, sig = fit_stats(row, f)
        b.errorbar(
            R[0],
            j,
            xerr=np.hypot(sig, 0.073 / D * R[0]),
            fmt="o",
            color=teal,
            ms=7,
            capsize=3,
            lw=2,
        )
        lo, hi = np.percentile(m, [16, 84])
        limits = masses(z[0], np.hypot(*z[2:4]), z[5], f["c"][0], np.array([1.1, 1.6]))[1]
        c.plot(limits, [j, j], color="#bdcdd7", lw=9, solid_capstyle="round")
        c.errorbar(
            m[0], j, xerr=[[m[0] - lo], [hi - m[0]]], fmt="o", color=ink, ms=6, lw=2, capsize=4
        )
        c.text(max(limits[1], hi) + 0.022, j, f"{m[0]:.2f}", ha="left", va="center", fontsize=9)
    mu, _, se, *_ = pool(pred, order)
    b.errorbar(mu, 5, xerr=se, fmt="D", ms=7, color=ink, capsize=3, lw=2)
    b.axhline(4.53, color=pale, lw=1)
    b.set_yticks(range(6), [*map(str, order), "Pooled"])
    b.axvline(1, color=teal, ls=":", lw=1.9)
    b.axvline(0.7, color=red, ls="--", lw=1.6)
    b.set(ylim=(5.55, -0.65), xlim=(0.45, 1.57), xlabel="Predicted speed / WIYN speed")
    note(b, "Dotted line = little light   ·   dashed = 30% suppression   ·   RMS errors")
    c.set(ylim=(5.17, -0.65), xlim=(0.29, 1.19), xlabel="Companion mass (solar masses)")
    c.axvline(0.53, color=teal, ls=":", lw=1.8)
    c.axvline(1.1, color=red, ls="--", lw=1.6)
    c.text(0.53, 4.85, "Earlier mean", color=teal, ha="center", fontsize=9)
    c.text(1.1, 4.85, "Turnoff", color=red, ha="center", fontsize=9)
    note(c, "Dark bars = 16–84% at adopted mass   ·   gray = varying primary, 1.1–1.6")
    row = data[4535]
    z, cc, K = catalog(row)
    t, y = np.array(row["vel"]).T
    mdl = -K * velocity(t, z)
    gamma = np.mean(y - mdl)
    phi = ((t - REF) / z[0]) % 1
    d.grid(axis="y", color=pale)
    d.axhline(np.mean(y), color=muted, ls=":", lw=1.5, label="Constant")
    line = -K * velocity(REF + z[0] * u, z)
    d.plot(u, gamma + line, color=teal, lw=2.3, label="Gaia prediction")
    d.plot(u, np.mean(y + mdl) - line, ls="--", color=red, lw=1.5, label="Mirror")
    for segment, m in [(t < 54000, "o"), (t >= 54000, "s")]:
        d.errorbar(
            phi[segment],
            y[segment],
            yerr=3.5,
            fmt=m,
            mfc="white" if m == "o" else ink,
            mec=ink,
            ms=5.6,
            ecolor="#89a0b4",
            lw=1,
        )
    d.set(
        xlim=(-0.02, 1.02),
        xlabel="Cycle from reference date  ·  published 977-day Gaia orbit",
        ylabel="WIYN velocity (km/s)",
    )
    d.legend(ncol=3, loc="lower center", fontsize=8.8, framealpha=0.93, edgecolor="none")
    note(d, "23 spectra  ·  circles before JD 2454000, squares later  ·  3.5 km/s floor")
    d.set_ylim(min(y) - 9, max(y) + 5)
    a.set_ylim(
        min(obs[use] - s[use] / abs(cos[use])) - 0.23,
        max(obs[use] + s[use] / abs(cos[use])) + 0.03,
    )
    fig.text(
        0.045,
        0.023,
        "Reference JD 2457500   /   Panels A–C use the original sample. Panel D is retrospective, with a fitted velocity offset for each curve. A faint ordinary star can mimic a white dwarf.",
        fontsize=9.4,
        color=muted,
    )
    fig.savefig(path, dpi=170)
    plt.close(fig)
