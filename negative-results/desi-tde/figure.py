"""Spectra and cleaned light curves for the deciding objects.

The pipeline measured every lead at its DESI catalogue redshift, and for two
of these four objects that redshift is wrong. Plotting them in the catalogue
frame would show what the ranking saw while putting every line marker in the
wrong place, so the spectra here sit in the best available rest frame and
each title says which redshift the pipeline used. JOURNAL.md reconciles the
competing values for ranks 1 and 18.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from mpl_toolkits.axes_grid1.inset_locator import inset_axes  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exposures import cleaned  # noqa: E402
from plots import cached  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")

# targetid, plotted redshift, title. Ranks 2 and 3 keep their catalogue
# redshift, because nothing here disputes it.
OBJECTS = [
    (39628007786155359, 0.047,
     "rank 1: SN Ia 2021aexj, plotted at TNS z=0.047\n"
     "pipeline measured it at DESI z=0.020"),
    (39627842551552063, None,
     "rank 2: unclassified fast flare, DESI z=0.103"),
    (39633493369555948, None,
     "rank 3: known TDE 2022emf, DESI z=0.081"),
    (39628036651352323, 0.0344,
     "rank 18: SN Ib/c 2021too, plotted at z=0.034\n"
     "pipeline measured it at DESI z=0.367"),
]
LINES = [(4686, "He II"), (4861, "H$\\beta$"), (5007, "[O III]"),
         (6563, "H$\\alpha$")]
BANDS = [("zg", "tab:green"), ("zr", "tab:red"), ("zi", "tab:purple")]


def binned(wave, flux, ivar, mask, z):
    w = wave / (1 + z)
    good = (mask == 0) & (ivar > 0) & (w > 3600) & (w < 7300)
    bins = np.arange(3600, 7300, 8)
    idx = np.digitize(w[good], bins)
    bx, by = [], []
    for j in range(len(bins)):
        if (idx == j).any():
            bx.append(bins[j])
            by.append(np.median(flux[good][idx == j]))
    return np.array(bx), np.array(by)


def draw_lightcurve(ax, d, row, label=True):
    for band, colour in BANDS:
        x = d[d.filtercode == band]
        if len(x):
            ax.errorbar(x.mjd, x.mag, yerr=x.magerr, fmt=".", ms=2,
                        alpha=0.5, color=colour, lw=0.4,
                        label=band if label else None)
    ax.axvline(row.min_mjd, color="k", lw=1.4)
    if row.max_mjd > row.min_mjd:
        ax.axvspan(row.min_mjd, row.max_mjd, color="k", alpha=0.15)


def main():
    v = pd.read_csv(os.path.join(HERE, "vetted.csv"))
    keys = {(int(r.targetid), r.survey)
            for r in v[v.targetid.isin([x[0] for x in OBJECTS])].itertuples()}
    spectra = cached(keys)
    fig, axes = plt.subplots(4, 2, figsize=(13, 11))
    for i, (tid, z_plot, title) in enumerate(OBJECTS):
        r = v[v.targetid == tid].iloc[0]
        wave, flux, ivar, mask = spectra[(tid, r.survey)]
        bx, by = binned(wave, flux, ivar, mask,
                        r.z if z_plot is None else z_plot)
        ax = axes[i, 0]
        ax.plot(bx, by, lw=0.8, color="k")
        ax.set_xlim(3600, 7300)
        lo, hi = np.nanpercentile(by, [1, 99.5])
        pad = 0.25 * (hi - lo)
        ax.set_ylim(lo - 0.2 * pad, hi + pad)
        for j, (x, name) in enumerate(LINES):
            ax.axvline(x, color="tab:red", lw=0.7, alpha=0.55)
            ax.text(x, hi + (0.95 if j % 2 == 0 else 0.45) * pad, name,
                    fontsize=8, color="tab:red", ha="center", va="top")
        ax.set_title(title, loc="left", fontsize=10)
        ax.set_xlabel("rest wavelength at the plotted redshift (Angstrom)")
        ax.set_ylabel("DESI flux\n($10^{-17}$ erg s$^{-1}$ cm$^{-2}$ $\\AA^{-1}$)",
                      fontsize=9)

        ax = axes[i, 1]
        path = os.path.join(ROOT, "data", "raw", "ztf", f"lead-{tid}.csv")
        d = cleaned(pd.read_csv(path), r.target_ra, r.target_dec)
        draw_lightcurve(ax, d, r)
        ax.invert_yaxis()
        ax.legend(fontsize=8, ncol=3, loc="best")
        ax.set_xlim(r.mean_mjd - 500, r.mean_mjd + 500)
        ax.set_xlabel("MJD (black line: DESI exposure)")
        ax.set_ylabel("ZTF catalogue mag")
        if i == 1:
            # Rank 2 turns on a handful of points, which the thousand-day
            # panel compresses into the exposure line.
            inset = inset_axes(ax, width="44%", height="62%", loc="center left",
                               borderpad=1.5)
            near = d[(d.mjd > r.min_mjd - 35) & (d.mjd < r.min_mjd + 75)]
            for band, colour in BANDS:
                x = near[near.filtercode == band]
                inset.errorbar(x.mjd - r.min_mjd, x.mag, yerr=x.magerr,
                               fmt="o", ms=3.5, lw=0.7, color=colour)
            inset.axvline(0, color="k", lw=1.2)
            inset.invert_yaxis()
            inset.set_xlim(-35, 75)
            inset.set_xlabel("days from DESI", fontsize=8)
            inset.set_ylabel("mag", fontsize=8)
            inset.tick_params(labelsize=8)
            inset.set_title("rank 2 flare", fontsize=9, loc="left")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figure.png"), dpi=150)


if __name__ == "__main__":
    main()
