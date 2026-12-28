"""Part B nominations and their independent tests, offline.

The nomination rule lives here once, so the follow-up download and the
analysis can't disagree about which candidates were tested. Gaia's own
classifier frequencies get checked before anything is called new.
"""

import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

from literature import SKYDEX_CLAIMED, SKYDEX_UNCLAIMED
from phot import template_test

HERE = Path(__file__).resolve().parent


def tables():
    sample = pd.read_csv(HERE / "sample.csv.gz", dtype={"source_id": str, "edr3": str})
    screen = pd.read_csv(HERE / "screen.csv.gz", dtype={"source_id": str})
    cat = json.loads(gzip.decompress((HERE / "catalogue.json.gz").read_bytes()))
    d = screen.merge(sample.dropna(subset=["source_id"]), on="source_id",
                     how="left", validate="m:1", suffixes=("", "_s"))
    eb4 = {r["source_id"] for r in cat["dr4"]["vari_eclipsing_binary"]}
    eb3 = {r["source_id"] for r in cat["dr3"]["vari_eclipsing_binary"]}
    d["in_eb4"] = d.source_id.isin(eb4)
    d["in_eb3"] = d.edr3.isin(eb3)
    d["discovery"] = ~d.in_eb4 & ~d.in_eb3 & ~d.in_jones.fillna(False).astype(bool)
    feat = {r["source_id"]: r for r in cat["dr4"]["vari_classifier_feature"]}

    def gaia_period(sid):
        r = feat.get(sid)
        if not r:
            return None
        out = {}
        for k in ("ls_frequency", "hybrid_frequency", "model_frequency"):
            if r.get(k):
                out[k] = 1 / r[k]
        return out

    d["gaia_classifier"] = d.source_id.map(gaia_period)

    def classifier_match(r):
        if not r.gaia_classifier:
            return False
        return any(abs(r.period / (p * q) - 1) < 0.01
                   for p in r.gaia_classifier.values() for q in (0.5, 1, 2))

    d["classifier_match"] = d.apply(classifier_match, axis=1)
    return d, cat


def nominations(d=None):
    if d is None:
        d, _ = tables()
    n = d[d.discovery & (d.power >= 0.20) & (d.flip_ge == 0)].copy()
    n = n.sort_values(["power", "source_id"], ascending=[False, True]).head(25)
    return n.reset_index(drop=True)


def benchmark_recovery(d, cat):
    """Did the same search recover catalogued eclipsing periods?"""
    rows = []
    eb = {r["source_id"]: 1 / r["frequency"]
          for r in cat["dr4"]["vari_eclipsing_binary"]}
    for sid, period in eb.items():
        hit = d[d.source_id == sid]
        if not len(hit):
            rows.append(dict(source_id=sid, catalogue_period=period, searched=False))
            continue
        r = hit.iloc[0]
        rows.append(dict(source_id=sid, name=r["name"], catalogue_period=period,
                         searched=True, period=float(r.period), power=float(r.power),
                         ratio=float(r.period / period),
                         recovered=bool(any(abs(r.period / (period * q) - 1) < 0.01
                                            for q in (0.5, 1, 2))),
                         exact=bool(abs(r.period / period - 1) < 0.01)))
    return rows


def _beta(r):
    return [r[f"beta{i}"] for i in range(5)]


def part_b():
    d, cat = tables()
    n = nominations(d)
    bench = benchmark_recovery(d, cat)
    external = []
    path = HERE / "external.csv.gz"
    series = pd.read_csv(path, dtype={"source_id": str, "object": str}) if path.exists() else pd.DataFrame()
    meta = json.loads((HERE / "external.json").read_text()) if (HERE / "external.json").exists() else {}
    tess = pd.read_csv(HERE / "tess.csv.gz", dtype={"source_id": str}) if (HERE / "tess.csv.gz").exists() else pd.DataFrame()
    for _, r in n.iterrows():
        tests = []
        if len(series):
            g = series[series.source_id == r.source_id]
            for (archive, obj, band), v in g.groupby(["archive", "object", "band"]):
                v = v.sort_values("t_tcb")
                y = v.flux.to_numpy(float)
                med = np.median(y)
                if not np.isfinite(med) or med == 0:
                    continue
                t = v.t_tcb.to_numpy(float)
                e = np.hypot(v.flux_error.to_numpy(float) / abs(med), 0.01)
                tests.append(dict(archive=archive, object=obj, band=band,
                                  sep_arcsec=float(v.sep_arcsec.iloc[0]),
                                  target=bool(v.target.iloc[0]),
                                  **template_test(t, y / med - 1, e, r.period, _beta(r))))
        tess_result = None
        if len(tess):
            frame = tess[tess.source_id == r.source_id]
            if len(frame):
                tess_result = dict(target=tess_test(frame, r.period, _beta(r)),
                                   controls=[tess_test(frame, r.period, _beta(r), c)
                                             for c in ("control1", "control2")])
        target = [t for t in tests if t.get("target") and "z" in t]
        controls = [t for t in tests if not t.get("target") and "z" in t]
        best = max(target, key=lambda t: t["z"], default=None)
        external.append(dict(
            source_id=r.source_id, name=r["name"], png=r.png, period=float(r.period),
            power=float(r.power), flip_max=float(r.flip_max), n_visits=int(r.n),
            amp1=float(r.amp1), amp2=float(r.amp2), resid_mad=float(r.resid_mad),
            g=float(r.phot_g_mean_mag) if np.isfinite(r.phot_g_mean_mag) else None,
            bp_rp=float(r.bp_rp) if np.isfinite(r.bp_rp) else None,
            pn_stat=r.pn_stat if isinstance(r.pn_stat, str) else None,
            classifier_match=bool(r.classifier_match),
            gaia_classifier=r.gaia_classifier,
            beta=_beta(r), tests=tests,
            best_target=best,
            max_control_z=float(max((t["z"] for t in controls), default=np.nan))
            if controls else None,
            tess=tess_result,
            skydex=("claimed" if r["name"] in SKYDEX_CLAIMED else
                    "unclaimed table" if r["name"] in SKYDEX_UNCLAIMED else "not listed"),
            promoted=bool(
                (best and best["z"] >= 4 and best["alpha"] > 0
                 and (not controls or best["z"] > max(t["z"] for t in controls)))
                or (tess_result and tess_result["target"].get("z", 0) >= 4
                    and tess_result["target"].get("alpha", 0) > 0
                    and all(tess_result["target"]["z"] > c.get("z", -99)
                            for c in tess_result["controls"]))),
        ))
    return dict(
        screened=int(len(d)), discovery=int(d.discovery.sum()),
        excluded=dict(eb4=int(d.in_eb4.sum()), eb3=int(d.in_eb3.sum()),
                      jones=int(d.in_jones.fillna(False).sum())),
        nominated_total=int((d.discovery & (d.power >= 0.20) & (d.flip_ge == 0)).sum()),
        power_over=int((d.discovery & (d.power >= 0.20)).sum()),
        benchmarks=bench,
        benchmark_summary=dict(
            searched=sum(b["searched"] for b in bench),
            recovered=sum(b.get("recovered", False) for b in bench),
            exact=sum(b.get("exact", False) for b in bench)),
        nominations=external, external_meta=meta,
    )


def tess_test(frame, period, beta, column="flux"):
    """Fixed Gaia waveform in TESS, with sector trends projected out first."""
    from phot import waveform
    xs, ys, groups = [], [], []
    for sector, g in frame.groupby("sector"):
        g = g.sort_values("t_tcb")
        if len(g) < 40:
            continue
        t = g.t_tcb.to_numpy(float)
        y = g[column].to_numpy(float)
        # No median scaling: sky subtraction can leave a negative median in a
        # nebula, and dividing by it would flip the sign of a real signal.
        z = np.column_stack([np.ones(len(t)), (t - t.mean()) / 10,
                             g[["c1", "c2", "c3"]].to_numpy(float)])
        a = np.column_stack([waveform(t, period, beta), y])
        a = a - z @ np.linalg.lstsq(z, a, rcond=None)[0]
        xs.append(a[:, 0]); ys.append(a[:, 1]); groups += [sector] * len(t)
    if not xs:
        return dict(n=0)
    x, y, groups = np.concatenate(xs), np.concatenate(ys), np.array(groups)
    if np.std(x) == 0:
        return dict(n=len(y), status="flat template after detrending")
    alpha = float(x @ y / (x @ x))
    resid = y - alpha * x
    # Sectors are the independent units; cadences inside one aren't.
    scores = np.array([x[groups == s] @ resid[groups == s] for s in np.unique(groups)])
    formal = float(np.sqrt(np.sum(resid**2) / max(len(y) - 1, 1) / (x @ x)))
    grouped = float(np.sqrt(np.sum(scores**2)) / (x @ x)) if len(scores) > 1 else formal
    sigma = max(formal, grouped)
    return dict(n=int(len(y)), sectors=int(len(np.unique(groups))), alpha=alpha,
                sigma=sigma, z=float(alpha / sigma) if sigma else 0.0)
