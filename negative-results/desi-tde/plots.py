"""Access to the cached DESI spectra, shared by the figure and the fits."""
import glob
import os

import numpy as np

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
