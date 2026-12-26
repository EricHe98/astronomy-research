"""The same ZTF pipeline, applied to every spectroscopically credible lead.

The first eighteen leads were mostly steady, which told me the spectroscopic
ranking alone can't pick the event. Rather than pretend otherwise, this
runs the identical light-curve code on the top few hundred vetted objects
and on matched controls, and the statistics will condition on that number.
"""
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ztf import lightcurve, summarise  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def one(args):
    kind, r = args
    name = f"{kind}-{int(r.targetid)}"
    try:
        s = summarise(lightcurve(r.target_ra, r.target_dec, name), r.mean_mjd)
    except Exception as e:
        print(f"{name}: {str(e)[:120]}", flush=True)
        s = {"n": 0}
    print(name, s.get("n"), s.get("zg_excess_mag"), flush=True)
    return {"targetid": int(r.targetid), "kind": kind, "z": r.z,
            "mean_mjd": r.mean_mjd, "target_ra": r.target_ra,
            "target_dec": r.target_dec,
            "likeness": getattr(r, "likeness", None), **s}


def main(n=300):
    v = pd.read_csv(os.path.join(HERE, "vetted.csv"))
    leads = v[v.oiii_snr < 10].head(n)
    d = pd.read_csv(os.path.join(HERE, "measured.csv"))
    agn = d[(d.spectype == "QSO") & (d.oiii_snr > 30)].sample(
        60, random_state=7)
    quiet = d[(d.spectype == "GALAXY") & (d.score < 2)].sample(
        60, random_state=7)
    jobs = ([("lead", r) for r in leads.itertuples()]
            + [("agn-control", r) for r in agn.itertuples()]
            + [("quiet-control", r) for r in quiet.itertuples()])
    with ThreadPoolExecutor(8) as ex:
        out = list(ex.map(one, jobs))
    res = pd.DataFrame(out)
    res.to_csv(os.path.join(HERE, "ztf-many.csv"), index=False)
    print(res.groupby("kind").zg_excess_mag.describe().to_string())
    print(res[res.kind == "lead"].sort_values(
        "zg_excess_mag", ascending=False).head(40).to_string())


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 300)
