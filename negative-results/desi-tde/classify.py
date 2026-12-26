"""Classify the deciding spectra against labelled templates on the same grid.

Each template gets one scale and one constant, fitted by least squares to
the binned rest-frame spectrum. The scale can't go negative, because an
inverted supernova isn't a physical template, and a lead never matches
against a template from its own target. The comparison isn't a posterior,
because the template libraries aren't complete and a best-of-many RMS
favours whichever class brought the most templates. It does stop anyone
from claiming a shape is distinctive when a known supernova fits it better.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plots import cached  # noqa: E402
from templates import GRID, shape, template_shape  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")


def fit(r, t):
    m = np.isfinite(r) & np.isfinite(t)
    if m.sum() < 120:
        return np.nan, np.nan
    A = np.column_stack([t[m], np.ones(m.sum())])
    coef, *_ = np.linalg.lstsq(A, r[m], rcond=None)
    if coef[0] < 0:
        # With the scale pinned at zero, the best constant is the mean.
        coef = np.array([0.0, np.mean(r[m])])
    resid = r[m] - A @ coef
    return float(np.sqrt(np.mean(resid ** 2))), float(coef[0])


def main():
    known = pd.read_csv(os.path.join(HERE, "impostors-known.csv"))
    sp = cached({(int(r.targetid), r.survey) for r in known.itertuples()})
    templates = {}
    for r in known.itertuples():
        key = (int(r.targetid), r.survey)
        if key in sp:
            w, f, iv, m = sp[key]
            templates.setdefault(r.label, []).append(
                (str(r.name), int(r.targetid), shape(w, f, iv, m, r.true_z)))
    templates["TDE"] += [
        ("14li", None, template_shape("wiserep/ASASSN-14li_2015-01-03_IMACS.txt", 0.0206, ROOT)),
        ("19qiz", None, template_shape("wiserep/AT2019qiz_2019-11-19_EFOSC2.txt", 0.01513, ROOT))]
    v = pd.read_csv(os.path.join(HERE, "vetted.csv"))
    x = v.head(40)
    sp = cached({(int(r.targetid), r.survey) for r in x.itertuples()})
    rows = []
    for i, r in enumerate(x.itertuples()):
        key = (int(r.targetid), r.survey)
        if key not in sp:
            continue
        w, f, iv, m = sp[key]
        s = shape(w, f, iv, m, r.z)
        row = {"rank": i + 1, "targetid": int(r.targetid), "z": r.z}
        for label, items in templates.items():
            # Leave one out by target, not by a hardcoded name, so a known
            # supernova in the top forty can't be its own best match either.
            fits = [(fit(s, t)[0], name) for name, tid, t in items
                    if t is not None and tid != int(r.targetid)]
            fits = [a for a in fits if np.isfinite(a[0])]
            if fits:
                best = min(fits)
                row[f"rms_{label}"] = best[0]
                row[f"best_{label}"] = best[1]
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(HERE, "classifications.csv"), index=False)
    print(out.to_string())


if __name__ == "__main__":
    main()
