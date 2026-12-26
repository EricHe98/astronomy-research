"""Stage 1: controls and injections of real TDE spectra into real hosts.

A TDE spectrum from WISeREP gets shifted to the host's redshift, scaled so
it carries a chosen fraction of the light near 5000 Angstrom rest, and added
to the host's own DESI pixels. The host's noise stays the host's noise.

Every recovery fraction here is conditional on reaching the pixel stage.
The injections never pass through the catalogue screen, because a synthetic
spectrum has no FastSpecFit row to screen, and completeness.py shows that
the screen loses a population comparable to the one it keeps. Read 65% as
"recovered once the pixels are in hand", never as survey completeness.
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hunt import is_lead  # noqa: E402
from retrieve import retrieve  # noqa: E402
from spectra import measure  # noqa: E402
from tap import COLUMNS, ELIGIBLE, query  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
RAW = os.path.join(ROOT, "data", "raw")

TEMPLATES = [
    ("ASASSN-14li", "wiserep/ASASSN-14li_2015-01-03_IMACS.txt", 0.0206),
    ("AT2019qiz-early", "wiserep/AT2019qiz_2019-10-20_EFOSC2.txt", 0.01513),
    ("AT2019qiz-late", "wiserep/AT2019qiz_2019-11-19_EFOSC2.txt", 0.01513),
]
FRACTIONS = [0.05, 0.10, 0.20, 0.35, 0.50, 0.75]


def controls(n=2000):
    path = os.path.join(RAW, "desi", "controls.csv")
    if os.path.exists(path):
        return pd.read_csv(path)
    df = query(f"SELECT {','.join(COLUMNS)} FROM desi_dr1.agngal "
               f"WHERE {ELIGIBLE} ORDER BY random_id LIMIT {n}")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, index=False)
    return df


def template_rest(rel, z):
    d = np.loadtxt(os.path.join(RAW, rel))
    w, f = d[:, 0] / (1 + z), d[:, 1] / 1e-17
    ok = np.isfinite(w) & np.isfinite(f)
    return w[ok], f[ok]


def inject(wave, flux, ivar, z, tw, tf, fraction):
    """Add the template at a chosen share of the 4800-5300 Angstrom light."""
    rest = wave / (1 + z)
    t = np.interp(rest, tw, tf, left=0.0, right=0.0)
    m = (rest >= 4800) & (rest <= 5300) & (ivar > 0)
    if m.sum() < 20 or np.median(t[m]) <= 0:
        return None
    host = np.median(flux[m])
    if host <= 0:
        return None
    # fraction = T / (T + H), measured on the median continuum there.
    scale = fraction / (1 - fraction) * host / np.median(t[m])
    return flux + scale * t


def main():
    df = controls()
    spectra = retrieve(df, "controls")
    rows, hosts = [], []
    for r in df.itertuples():
        key = (int(r.targetid), r.survey)
        if key not in spectra:
            continue
        wave, flux, ivar, mask = spectra[key]
        m = measure(wave, flux, ivar, r.z, mask)
        rows.append({"targetid": int(r.targetid), "survey": r.survey,
                     "z": r.z, "kind": "control", **m})
        hosts.append((r, wave, flux, ivar, mask))
    control = pd.DataFrame(rows)
    control.to_csv(os.path.join(HERE, "controls.csv"), index=False)
    print(f"controls measured: {len(control)}")
    print(control.score.describe(percentiles=[.5, .9, .99, .999]).to_string())

    # Inject into every fourth host, which keeps the trials spread across
    # redshift and brightness without pretending they're independent galaxies.
    trials = []
    for name, rel, tz in TEMPLATES:
        tw, tf = template_rest(rel, tz)
        for r, wave, flux, ivar, mask in hosts[::4]:
            for frac in FRACTIONS:
                new = inject(wave, flux, ivar, r.z, tw, tf, frac)
                if new is None:
                    continue
                m = measure(wave, new, ivar, r.z, mask)
                trials.append({"template": name, "fraction": frac,
                               "targetid": int(r.targetid), "z": r.z, **m})
        print(f"{name}: done", flush=True)
    inj = pd.DataFrame(trials)
    inj.to_csv(os.path.join(HERE, "injections.csv"), index=False)

    summary = {}
    for thr in [8, 10, 12, 15, 18]:
        summary[str(thr)] = {
            "control_fpr": float((control.score >= thr).mean()),
            "control_n": int((control.score >= thr).sum()),
            "recovery": {
                f"{name}|{frac}": float((g.score >= thr).mean())
                for (name, frac), g in inj.groupby(["template", "fraction"])},
        }
    # The exact lead gate from hunt.py, applied to the same rows. An earlier
    # version of calibration.json carried these numbers typed by hand, which
    # meant a rerun silently erased them, so the code generates them now and
    # keeps the numerators and denominators rather than rounded percentages.
    def gate(rows):
        return {"leads": int(is_lead(rows).sum()), "total": int(len(rows))}

    is_lead_gate = {
        "conditional_on": "reaching the pixel stage; the catalogue screen "
                          "is not applied to injections or controls",
        "controls": gate(control),
        "recovery": {f"{name}|{frac}": gate(g) for (name, frac), g
                     in inj.groupby(["template", "fraction"])},
        "note": "Exact lead cuts from hunt.is_lead; thresholds above are "
                "score-only.",
    }
    with open(os.path.join(HERE, "calibration.json"), "w") as f:
        json.dump({"n_controls": len(control), "n_injections": len(inj),
                   "thresholds": summary, "is_lead_gate": is_lead_gate},
                  f, indent=1)
    print(json.dumps(is_lead_gate, indent=1))
    print(inj.groupby(["template", "fraction"]).score.median().to_string())
    print(json.dumps(summary, indent=1)[:3000])


if __name__ == "__main__":
    main()
