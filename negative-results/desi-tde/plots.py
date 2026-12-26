"""Contact sheets, because a score can't tell you a spectrum is a star."""
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")


def cached(keys=None):
    out = {}
    for p in glob.glob(os.path.join(ROOT, "data/raw/desi/spectra/*.npz")):
        try:
            d = np.load(p, allow_pickle=True)
            tids, surveys = d["targetid"], d["survey"]
        except Exception:
            continue
        for i in range(len(tids)):
            key = (int(tids[i]), str(surveys[i]))
            if keys is not None and key not in keys:
                continue
            out[key] = (d["wavelength"], d["flux"][i], d["ivar"][i], d["mask"][i])
        d.close()
    return out


def sheet(rows, path, spectra=None):
    spectra = spectra or cached({(int(r.targetid), r.survey) for r in rows.itertuples()})
    n = len(rows)
    fig, axes = plt.subplots(n, 1, figsize=(11, 2.2 * n), squeeze=False)
    for ax, (_, r) in zip(axes[:, 0], rows.iterrows()):
        key = (int(r.targetid), r.survey)
        if key not in spectra:
            ax.set_title(f"{key} not cached")
            continue
        w, f, iv, m = spectra[key]
        w = w / (1 + r.z)
        good = (m == 0) & (iv > 0) & (w > 3600) & (w < 7300)
        # Bin for legibility; the measurements used every pixel.
        bins = np.arange(3600, 7300, 6)
        idx = np.digitize(w[good], bins)
        bx = [bins[i] for i in range(len(bins)) if (idx == i).any()]
        by = [np.median(f[good][idx == i]) for i in range(len(bins)) if (idx == i).any()]
        ax.plot(bx, by, lw=0.8, color="black")
        for x, lab in [(4100, "NIII"), (4686, "HeII"), (4861, "Hb"),
                       (5007, "[OIII]"), (6563, "Ha")]:
            ax.axvline(x, color="tab:red", lw=0.6, alpha=0.6)
            ax.text(x, ax.get_ylim()[1], lab, fontsize=7, color="tab:red",
                    ha="center", va="top")
        ax.set_xlim(3600, 7300)
        title = (f"{int(r.targetid)} {r.survey} z={r.z:.3f} score={r.score:.1f} "
                 f"HeII={r.heii_snr:.1f} Bowen={r.bowen4100_snr:.1f} "
                 f"Ha={r.halpha_snr:.1f} [OIII]={r.oiii_snr:.1f} "
                 f"blue={r.blue_ratio:.2f} MJD={r.mean_mjd:.0f}")
        ax.set_title(title, fontsize=9, loc="left")
        ax.tick_params(labelsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


if __name__ == "__main__":
    df = pd.read_csv(sys.argv[1])
    print(sheet(df, sys.argv[2]))
