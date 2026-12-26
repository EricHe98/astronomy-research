"""One figure for the Peter Pan SPHEREx result, from the committed tables.

Usage: ``python figure.py [--data-dir DIR] [--output PATH]``

The figure reads only ``data/results.csv``, ``data/spectra.csv``,
``data/epochs.csv`` and ``data/evidence.json``, so a clean checkout can
redraw it without an archive cache or a rerun of the analysis.

The panels follow the argument rather than the code. Median spectra show
where the excess lives, f46 against age shows the stars behind those
medians with the diskless band underneath them, and the rim temperatures
say what kind of dust could make it. The light curves then bring in the
independent sixteen years of WISE, and the last row keeps the two checks
that could embarrass the spectrum result on the same page: the
simultaneous dichroic pairs, which don't care about epoch or scale, and
the 3.3 um PAH index against its control scatter. Stars Test C excluded
from the headline appear as open grey crosses in the age panel instead
of disappearing.
"""

import argparse
import json
import zlib
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent

# Okabe-Ito, with a marker or linestyle carrying each group as well, so
# the figure doesn't depend on colour alone.
GROUPS = {
    "young": dict(label="Young full disks (<10 Myr)", short="Young\n<10 Myr",
                  color="#0072B2", marker="o", linestyle="-"),
    "old_10_25": dict(label="Old, figure-recovered 10–25 Myr", short="Old\n10–25 Myr",
                      color="#E69F00", marker="s", linestyle="-"),
    "old_25plus": dict(label="Old, figure-recovered >25 Myr", short="Old\n>25 Myr",
                       color="#D55E00", marker="^", linestyle="-"),
    "confirmed": dict(label="Confirmed systems", short="Confirmed",
                      color="#009E73", marker="*", linestyle="--"),
    "diskless": dict(label="Diskless controls", short="Diskless",
                     color="#666666", marker="o", linestyle="-"),
}
HEADLINE = ("young", "old_10_25", "old_25plus")


def _jitter(ids, width=0.16):
    """Deterministic jitter, so a redraw doesn't move the stars."""
    return np.array([(zlib.crc32(str(i).encode()) % 1000 / 1000 - 0.5) * width
                     for i in ids])


def _stars(results, name):
    d = results[results.analysis_group == name]
    return d[d.in_headline] if name in HEADLINE else d


def _label(results, name):
    return f"{GROUPS[name]['label']} (n={len(_stars(results, name))})"


def _panel(ax, letter, title):
    ax.set_title(f"({letter})  {title}", loc="left", fontsize=11, fontweight="bold")
    ax.grid(axis="y", alpha=0.18, linewidth=0.7)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def _finite(frame, *columns):
    m = np.ones(len(frame), bool)
    for c in columns:
        m &= np.isfinite(frame[c].values.astype(float))
    return frame[m]


def spectra_panel(ax, results, spectra):
    _panel(ax, "a", "Median SPHEREx spectrum over the photosphere")
    for lo, hi, name in ((2.0, 2.4, "f22"), (3.2, 3.8, "f35"), (4.4, 5.0, "f46")):
        ax.axvspan(lo, hi, color="0.85", alpha=0.35, linewidth=0, zorder=0)
        ax.text(np.sqrt(lo * hi), 0.985, name, transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=8, color="0.35")
    control = spectra[spectra.analysis_group == "diskless"]
    band = control.groupby("wl").ratio.quantile([0.16, 0.5, 0.84]).unstack()
    if len(band):
        ax.fill_between(band.index, band[0.16], band[0.84], color="0.65", alpha=0.35,
                        linewidth=0, label="Diskless 16–84%")
        ax.plot(band.index, band[0.5], color=GROUPS["diskless"]["color"], lw=1.2)
    tops = [1.2]
    for name in (*HEADLINE, "confirmed"):
        ids = set(_stars(results, name).id)
        d = spectra[spectra.id.isin(ids)]
        median = d.groupby("wl").ratio.median()
        median = median[np.isfinite(median)]
        if not len(median):
            continue
        tops.append(float(median.max()))
        style = GROUPS[name]
        ax.plot(median.index, median.values, color=style["color"], lw=2.2,
                linestyle=style["linestyle"], marker=style["marker"], ms=3.5,
                markevery=3, label=_label(results, name))
    ax.axhline(1.0, color="0.25", lw=0.9)
    ax.set_xscale("log")
    ax.set_xlim(0.74, 5.1)
    ax.set_xticks([0.8, 1, 1.5, 2, 3, 4, 5], ["0.8", "1", "1.5", "2", "3", "4", "5"])
    ax.set_ylim(0.72, max(tops) * 1.10 + 0.08)
    ax.set_xlabel("Wavelength (µm)")
    ax.set_ylabel("Flux / diskless photosphere")
    ax.legend(fontsize=8.5, frameon=False, loc="upper left")


def age_panel(fig, ax, results, evidence):
    _panel(ax, "b", "4.6 µm excess against age, coloured by mass")
    control = evidence["controls"]["f46"]
    median, sigma = control["median"] or 0.0, control["robust_sigma"] or 0.05
    ax.axhspan(median - 3 * sigma, median + 3 * sigma, color="0.65", alpha=0.30,
               linewidth=0, label="Diskless median ±3σ")
    ax.axhline(median, color="0.35", lw=0.9)
    for age in (10, 25):
        ax.axvline(age, color="0.75", lw=0.9, linestyle=":")
    norm = LogNorm(vmin=0.12, vmax=1.6)
    excluded = _finite(results[results.analysis_group.isin(HEADLINE)
                               & ~results.in_headline], "age", "f46")
    if len(excluded):
        ax.scatter(10 ** (np.log10(excluded.age) + _jitter(excluded.id, 0.05)),
                   excluded.f46, marker="x", s=55, color="0.45", linewidths=1.1,
                   label="Excluded by Test C", zorder=3)
    shown = None
    for name in (*HEADLINE, "confirmed"):
        d = _finite(_stars(results, name), "age", "f46")
        style = GROUPS[name]
        # Stars without a published mass still belong in the panel, in grey.
        plain = d[~np.isfinite(d.mass.astype(float))]
        if len(plain):
            ax.scatter(10 ** (np.log10(plain.age) + _jitter(plain.id, 0.05)), plain.f46,
                       marker=style["marker"], s=95 if name == "confirmed" else 55,
                       facecolor="white", edgecolor=style["color"], linewidth=1.2, zorder=4)
        d = d[np.isfinite(d.mass.astype(float))]
        if len(d):
            shown = ax.scatter(
                10 ** (np.log10(d.age) + _jitter(d.id, 0.05)), d.f46, c=d.mass,
                cmap="viridis", norm=norm, marker=style["marker"],
                s=130 if name == "confirmed" else 58, edgecolor="0.2", linewidth=0.5,
                zorder=5, label=GROUPS[name]["short"].replace("\n", " "))
        med = _finite(_stars(results, name), "f46")
        if name in HEADLINE and len(med):
            ages = {"young": (2.2, 9.3), "old_10_25": (10.7, 23.5),
                    "old_25plus": (26.5, 115)}[name]
            ax.plot(ages, [med.f46.median()] * 2, color=style["color"], lw=2.6,
                    solid_capstyle="round", zorder=6)
    ax.set_xscale("log")
    ax.set_xlim(2, 130)
    ax.set_xticks([3, 5, 10, 25, 50, 100], ["3", "5", "10", "25", "50", "100"])
    ax.set_yscale("asinh", linear_width=0.25)
    values = _finite(results[results.analysis_group.isin((*HEADLINE, "confirmed"))], "f46").f46
    top = max(1.0, float(values.max()) * 1.15) if len(values) else 1.0
    ax.set_ylim(-0.35, top)
    ticks = [t for t in (-0.2, 0, 0.2, 0.5, 1, 2, 4, 8) if -0.35 <= t <= top]
    ax.set_yticks(ticks)
    ax.set_xlabel("Cluster or association age (Myr; points jittered slightly)")
    ax.set_ylabel("f46 = excess / photosphere, 4.4–5.0 µm")
    if shown is not None:
        bar = fig.colorbar(shown, ax=ax, pad=0.015, fraction=0.045)
        bar.set_label("Mass (M$_\\odot$)", fontsize=9)
        bar.ax.set_yticks([0.15, 0.25, 0.5, 1.0, 1.5])
        bar.ax.set_yticklabels(["0.15", "0.25", "0.5", "1", "1.5"])
        bar.ax.tick_params(labelsize=8)
    ax.legend(fontsize=8.5, frameon=False, loc="lower left")


def rim_panel(ax, results):
    _panel(ax, "c", "Rim temperature where the excess is detected")
    names = (*HEADLINE, "confirmed")
    for x, name in enumerate(names):
        d = _stars(results, name)
        seen = _finite(d, "rim_T")
        style = GROUPS[name]
        if len(seen):
            lo = np.where(np.isfinite(seen.rim_T_lo), seen.rim_T - seen.rim_T_lo, 0)
            hi = np.where(np.isfinite(seen.rim_T_hi), seen.rim_T_hi - seen.rim_T, 0)
            ax.errorbar(x + _jitter(seen.id, 0.34), seen.rim_T, yerr=[lo, hi],
                        fmt=style["marker"], ms=7 if name == "confirmed" else 5.5,
                        color=style["color"], ecolor=style["color"], elinewidth=0.7,
                        alpha=0.85, capsize=0, zorder=3)
            q = seen.rim_T.quantile([0.25, 0.5, 0.75])
            ax.plot([x - 0.28, x + 0.28], [q[0.5]] * 2, color="0.15", lw=2.4, zorder=4)
            ax.plot([x, x], [q[0.25], q[0.75]], color="0.15", lw=1.2, zorder=4)
        total = int(d.f46.notna().sum())
        ax.text(x, 0.97, f"{len(seen)}/{total} detected",
                transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=8.5,
                color="0.3")
    ax.set_xticks(range(len(names)), [GROUPS[n]["short"] for n in names])
    ax.set_xlim(-0.55, len(names) - 0.45)
    ax.set_ylim(200, 2250)
    ax.set_ylabel("Single-blackbody rim temperature (K)")
    ax.text(0.01, 0.03, "bars: median and interquartile range;\n"
                        "undetected stars carry f46 upper limits in results.csv",
            transform=ax.transAxes, fontsize=8, color="0.35", va="bottom")


def _star_name(r, tid):
    if isinstance(r.get("short_name"), str) and r.short_name:
        return r.short_name
    cluster = str(r.cluster).replace("_", " ") if pd.notna(r.cluster) else "cluster star"
    return f"{cluster} …{str(tid)[-5:]}"


def lightcurve_stars(results, epochs):
    """J0808 first, then largest flagged clean stars; blended flags are deblending artifacts."""
    results = results[~results.severely_blended] if "severely_blended" in results else results
    chosen = []
    j0808 = results[(results.id == "c_J0808") | (results.short_name == "J0808")]
    if len(j0808):
        chosen.append(j0808.iloc[0].id)
    flagged = epochs[epochs.flag.fillna("") != ""].copy() if len(epochs) else epochs
    if len(flagged):
        flagged["strength"] = np.nanmax(
            np.abs(flagged[["dm_W1_neowise", "dm_W2_neowise"]].values.astype(float)), axis=1)
        for tid in flagged.sort_values("strength", ascending=False).id:
            if tid not in chosen and tid in set(results.id):
                chosen.append(tid)
            if len(chosen) >= 4:
                break
    if len(chosen) < 4:
        variables = results[results.ben_variable & (results.n_spherex_epochs > 0)]
        for tid in variables.id:
            if tid not in chosen:
                chosen.append(tid)
            if len(chosen) >= 4:
                break
    return chosen[:4]


def lightcurve_panel(ax, results, epochs):
    _panel(ax, "d", "Sixteen years of WISE, then SPHEREx")
    styles = {
        "AllWISE": dict(marker="s", ms=5, color="#666666", label="AllWISE W2"),
        "NEOWISE": dict(marker="o", ms=4.5, color="#0072B2", label="NEOWISE-R W2"),
        "SPHEREx": dict(marker="D", ms=6, color="#D55E00", label="SPHEREx synthetic W2"),
    }
    ids = lightcurve_stars(results, epochs)
    by_id = results.set_index("id")
    deviations = epochs[epochs.id.isin(ids)].dm_W2_neowise if len(epochs) else []
    deviations = np.asarray(deviations, float)
    spread = float(np.nanmax(np.abs(deviations))) if np.isfinite(deviations).any() else 0.3
    step = max(0.75, np.ceil(spread * 2.4 * 2) / 2)
    for k, tid in enumerate(ids):
        offset = (len(ids) - 1 - k) * step
        r = by_id.loc[tid]
        d = epochs[epochs.id == tid]
        ax.axhline(offset, color="0.82", lw=0.9, zorder=0)
        for survey, style in styles.items():
            s = _finite(d[d.survey == survey], "year", "dm_W2_neowise")
            if not len(s):
                continue
            ax.errorbar(s.year, offset - s.dm_W2_neowise, yerr=s.W2e,
                        fmt=style["marker"], ms=style["ms"], color=style["color"],
                        ecolor=style["color"], elinewidth=0.8, capsize=0,
                        label=style["label"] if k == 0 else None, zorder=3)
            w1 = _finite(d[d.survey == survey], "year", "dm_W1_neowise")
            if survey == "SPHEREx" and len(w1):
                ax.scatter(w1.year, offset - w1.dm_W1_neowise, marker="D", s=42,
                           facecolor="none", edgecolor="#D55E00", linewidth=1.0,
                           label="SPHEREx W1" if k == 0 else None, zorder=3)
        flagged = d[d.flag.fillna("") != ""]
        for band in ("W1", "W2"):
            hits = flagged[flagged[f"flag_{band}"].astype(str).str.lower() == "true"] \
                if f"flag_{band}" in flagged else flagged
            hits = _finite(hits, "year", f"dm_{band}_neowise")
            if len(hits):
                ax.scatter(hits.year, offset - hits[f"dm_{band}_neowise"], s=190,
                           facecolor="none", edgecolor="0.1", linewidth=1.3, zorder=4)
        flags = sorted(set(d.flag.dropna()) - {""})
        note = f" · {'/'.join(flags)}" if flags else ""
        variable = " · Ben variable" if bool(r.ben_variable) else ""
        ax.text(2009.8, offset + step * 0.34,
                f"{_star_name(r, tid)}  ({r.age:.0f} Myr{variable}{note})",
                fontsize=9, fontweight="bold", va="bottom")
    ax.set_xlim(2009.6, 2027.6)
    ax.set_xticks([2010, 2013, 2016, 2019, 2022, 2025])
    ax.set_yticks([])
    ax.set_xlabel("Year")
    ax.set_ylabel("Brightening from the NEOWISE median,\n−Δm (mag, stars offset)")
    # A scale bar, because offset light curves have no readable y axis.
    y = -step * 0.52
    ax.plot([2025.2, 2025.2], [y, y + 0.5], color="0.2", lw=2)
    ax.text(2025.45, y + 0.25, "0.5 mag", fontsize=8.5, va="center")
    ax.set_ylim(-step * 1.02, max(len(ids) - 1, 0) * step + step * 0.62)
    ax.legend(fontsize=8.5, frameon=False, loc="lower left", ncols=2)


def pair_panel(ax, results):
    _panel(ax, "e", "Simultaneous dichroic pairs agree with the spectra?")
    pairs = ["pair_D1D4", "pair_D2D5", "pair_D3D6"]
    control = results[results.analysis_group == "diskless"]
    for x, pair in enumerate(pairs):
        values = control[pair].dropna()
        if len(values):
            q = values.quantile([0.16, 0.84])
            ax.plot([x, x], [q[0.16], q[0.84]], color="0.65", lw=9, alpha=0.45,
                    solid_capstyle="round", zorder=1)
    for name in (*HEADLINE, "confirmed"):
        d = _stars(results, name)
        medians = [d[p].median() if d[p].notna().any() else np.nan for p in pairs]
        lo = [d[p].median() - d[p].quantile(0.25) if d[p].notna().sum() > 2 else 0
              for p in pairs]
        hi = [d[p].quantile(0.75) - d[p].median() if d[p].notna().sum() > 2 else 0
              for p in pairs]
        style = GROUPS[name]
        shift = {"young": -0.09, "old_10_25": -0.03, "old_25plus": 0.03,
                 "confirmed": 0.09}[name]
        ax.errorbar(np.arange(3) + shift, medians, yerr=[lo, hi],
                    fmt=style["marker"] + style["linestyle"], ms=7, lw=1.6,
                    color=style["color"], ecolor=style["color"], elinewidth=1.0,
                    capsize=3, label=GROUPS[name]["label"], zorder=3)
    ax.axhline(0, color="0.25", lw=0.9)
    ax.set_xticks(range(3), ["D1/D4\nlong 2.4–3.8 µm\n(checks f35)",
                             "D2/D5\nlong 3.8–4.4 µm",
                             "D3/D6\nlong 4.4–5.0 µm\n(checks f46)"], fontsize=9)
    ax.set_xlim(-0.45, 2.45)
    ax.set_ylabel("Median pair excess over template ratio")
    ax.text(0.99, 0.03, "grey: diskless 16–84%; bars: interquartile range",
            transform=ax.transAxes, fontsize=8, color="0.35", ha="right")
    ax.legend(fontsize=8.5, frameon=False, loc="upper left")


def pah_panel(ax, results, evidence):
    _panel(ax, "f", "3.3 µm PAH index")
    control = evidence["controls"]["pah"]
    median, sigma = control["median"] or 0.0, control["robust_sigma"] or 0.05
    ax.axhspan(median - sigma, median + sigma, color="0.65", alpha=0.30, linewidth=0)
    ax.axhline(median + 3 * sigma, color="0.35", lw=1.0, linestyle="--")
    ax.text(4.42, median + 3 * sigma, "  control +3σ", fontsize=8.5, color="0.3",
            va="bottom", ha="right")
    names = (*HEADLINE, "confirmed", "diskless")
    for x, name in enumerate(names):
        d = _finite(_stars(results, name), "pah")
        style = GROUPS[name]
        if not len(d):
            continue
        ax.scatter(x + _jitter(d.id, 0.36), d.pah, marker=style["marker"],
                   s=72 if name == "confirmed" else 42, color=style["color"],
                   edgecolor="0.25", linewidth=0.4, alpha=0.88, zorder=3)
        q = d.pah.quantile([0.25, 0.5, 0.75])
        ax.plot([x - 0.28, x + 0.28], [q[0.5]] * 2, color="0.15", lw=2.4, zorder=4)
        ax.plot([x, x], [q[0.25], q[0.75]], color="0.15", lw=1.2, zorder=4)
        stack = evidence.get("groups", {}).get(name, {}).get("pah_stack", {})
        if stack.get("pah_stack") is not None:
            err = stack.get("pah_stack_bootstrap_sigma") or 0
            ax.errorbar([x + 0.34], [stack["pah_stack"]], yerr=[err], fmt="D", ms=6,
                        color="0.1", ecolor="0.1", capsize=3, zorder=5)
    ax.set_xticks(range(len(names)), [GROUPS[n]["short"] for n in names])
    ax.set_xlim(-0.55, len(names) - 0.3)
    ax.set_ylabel("PAH index (feature / continuum − 1)")
    ax.legend(handles=[Line2D([], [], marker="D", color="0.1", linestyle="none",
                              label="Group stack ± bootstrap")],
              fontsize=8.5, frameon=False, loc="upper right")


def main(data_dir=None, output=None):
    """Draw the figure and return its path."""
    data = Path(data_dir) if data_dir is not None else HERE / "data"
    output = Path(output) if output is not None else HERE / "peter-pan-spherex.png"
    results = pd.read_csv(data / "results.csv",
                          dtype=dict(id=str, cluster=str, short_name=str,
                                     analysis_group=str, spherex_flag=str))
    spectra = pd.read_csv(data / "spectra.csv", dtype=dict(id=str))
    epochs = pd.read_csv(data / "epochs.csv", dtype=dict(id=str, survey=str, flag=str))
    evidence = json.loads((data / "evidence.json").read_text())
    for c in ("in_headline", "ben_variable"):
        results[c] = results[c].astype(str).str.lower().isin(("true", "1"))

    plt.rcParams.update({
        "font.size": 10, "axes.labelsize": 10, "xtick.labelsize": 9,
        "ytick.labelsize": 9, "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })
    fig, axes = plt.subplots(3, 2, figsize=(13.5, 11.5))
    spectra_panel(axes[0, 0], results, spectra)
    age_panel(fig, axes[0, 1], results, evidence)
    rim_panel(axes[1, 0], results)
    lightcurve_panel(axes[1, 1], results, epochs)
    pair_panel(axes[2, 0], results)
    pah_panel(axes[2, 1], results, evidence)
    fig.tight_layout(h_pad=2.2, w_pad=2.4)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=200)
    plt.close(fig)
    print(output)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data-dir", help="directory holding the committed tables")
    parser.add_argument("--output", help="where to write the PNG")
    args = parser.parse_args()
    main(args.data_dir, args.output)
