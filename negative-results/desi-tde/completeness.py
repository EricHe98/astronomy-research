"""What the catalogue screen loses, measured on a random non-screened sample.

The sample is 3,000 eligible spectra that fail every screen clause, drawn in
random_id order exactly as calibrate.py draws its controls:

    SELECT <tap.COLUMNS> FROM desi_dr1.agngal
    WHERE <tap.ELIGIBLE> AND NOT (<tap.SCREEN>)
    ORDER BY random_id LIMIT 3000

Nine of them still pass the pixel lead cuts. Scaled to the 6,385,402
eligible spectra outside the screen, that rate points to roughly 19,000
window leads the screen never retrieved, against 6,593 inside it. Most of
those leads will be active nuclei and mis-redshifted spectra rather than
disruptions, because the window score selects those efficiently, but the
comparison sets the scale of the loss. This search can't price its own
completeness from the screened set alone.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hunt import is_lead  # noqa: E402
from retrieve import retrieve  # noqa: E402
from spectra import measure  # noqa: E402
from tap import COLUMNS, ELIGIBLE, SCREEN, query  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "..", "..", "data", "raw")


def nonscreened(n=3000):
    path = os.path.join(RAW, "desi", "nonscreened.csv")
    if os.path.exists(path):
        return pd.read_csv(path)
    df = query(f"SELECT {','.join(COLUMNS)} FROM desi_dr1.agngal "
               f"WHERE {ELIGIBLE} AND NOT ({SCREEN}) "
               f"ORDER BY random_id LIMIT {n}")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, index=False)
    return df


def main():
    df = nonscreened()
    os.environ["RETRIEVE_PATHS"] = "1"
    paths = retrieve(df, "nonscreened")
    by_key = {(int(r.targetid), r.survey): r for r in df.itertuples()}
    rows = []
    for path in paths:
        d = np.load(path, allow_pickle=True)
        for i in range(len(d["targetid"])):
            r = by_key.get((int(d["targetid"][i]), str(d["survey"][i])))
            if r is not None:
                rows.append({**r._asdict(),
                             **measure(d["wavelength"], d["flux"][i],
                                       d["ivar"][i], r.z, d["mask"][i])})
        d.close()
    out = pd.DataFrame(rows).drop(columns=["Index"], errors="ignore")
    out["lead"] = is_lead(out)
    out.to_csv(os.path.join(HERE, "nonscreened-measured.csv"), index=False)
    print(len(out), int(out.lead.sum()), out.score.max())
    cols = ["targetid", "z", "score", "heii_snr", "halpha_snr", "oiii_snr",
            "blue_ratio"]
    print(out.nlargest(20, "score")[cols].to_string())


if __name__ == "__main__":
    main()
