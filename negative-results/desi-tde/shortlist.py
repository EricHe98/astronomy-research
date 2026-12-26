"""Stage 2b: turn thousands of window leads into a frozen short list.

The window score was never meant to separate a disruption from an active
nucleus, and it doesn't. This step fits line profiles to every lead whose
narrow [O III] isn't already dominant, then ranks what's left by how much it
looks like the known events: very broad smooth Balmer emission, helium if
it's there, a blue continuum, and forbidden lines that stay weak.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plots import cached  # noqa: E402
from vet import vet  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def measured():
    parts = [pd.read_csv(p) for p in sorted(glob.glob(os.path.join(HERE, "measured-*.csv")))]
    d = pd.concat(parts, ignore_index=True)
    return d.drop_duplicates(["targetid", "survey"], keep="first")


def tde_likeness(d):
    """One ranking, built from the fitted shapes and nothing from ZTF."""
    s = np.zeros(len(d))
    s += np.clip(d.heii_snr, -3, 10) * 1.2
    s += np.clip(d.bowen4100_snr, -3, 8) * 0.5
    s += np.clip((d.ha_fwhm_kms0 - 3500) / 1000, -3, 8)
    s += np.clip((2.5 - d.core_wing) * 3, -6, 6)
    s += np.clip((d.blue_ratio - 1.0) * 12, -6, 8)
    s -= np.clip(d.oiii_snr - 3, 0, 20) * 0.8
    s += np.clip(d.halpha_snr / 10, 0, 4)
    s += np.clip(d.fex_snr, -2, 6) * 0.4
    return s


def main():
    d = measured()
    print(f"measured {len(d)}, window leads {int(d.lead.sum())}", flush=True)
    d.to_csv(os.path.join(HERE, "measured.csv"), index=False)
    # Backup-programme rows are overwhelmingly stars with a nonsense
    # redshift, and a dominant [O III] line is a narrow-line region that a
    # fresh disruption hasn't built. Both go before the expensive fits.
    x = d[d.lead & (d.program != "backup") & (d.oiii_snr < 15)].copy()
    print(f"fitting profiles for {len(x)}", flush=True)
    spectra = cached({(int(r.targetid), r.survey) for r in x.itertuples()})
    rows = []
    for i, r in enumerate(x.itertuples()):
        key = (int(r.targetid), r.survey)
        if key not in spectra:
            continue
        w, f, iv, m = spectra[key]
        rows.append({**r._asdict(), **vet(w, f, iv, m, r.z)})
        del spectra[key]
        if i % 500 == 0:
            print(f"  {i}/{len(x)}", flush=True)
    out = pd.DataFrame(rows).drop(columns=["Index"], errors="ignore")
    out["likeness"] = tde_likeness(out)
    out = out.sort_values("likeness", ascending=False)
    out.to_csv(os.path.join(HERE, "vetted.csv"), index=False)
    cols = ["targetid", "survey", "program", "z", "likeness", "score",
            "heii_snr", "bowen4100_snr", "hbeta_snr", "halpha_snr",
            "oiii_snr", "blue_ratio", "core_wing", "ha_fwhm_kms0",
            "mean_mjd", "logmstar"]
    print(out[cols].head(60).to_string())


if __name__ == "__main__":
    main()
