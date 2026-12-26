"""Benchmark reveal, per-star recovery and blocked trial counts."""

import sys

import numpy as np
import pandas as pd
from gas_blind import mapping
from gas_lines import OFFSETS
from gas_sample import D, sha
from scipy.stats import binomtest


def result(mode):
    t = pd.read_csv(D / (mode + "_scores.csv"), dtype={"tag": str})
    m = mapping(mode)
    assert len(t) == len(m) and set(t.tag) == set(m.tag)
    return t.merge(m, on="tag", validate="1:1", suffixes=("", "_catalog"))


def pilot():
    t = result("pilot")
    w = t[t["sample"] == "comparison"]
    a = w[w.eligible]
    gold = t[t["sample"] == "legacy"]
    current = t[(t["sample"] == "known") & t.eligible]
    inj = pd.read_csv(D / "pilot_injections.csv", dtype={"tag": str})
    inj = inj[inj.tag.isin(a.loc[~a.flag, "tag"])].copy()
    assert len(inj) == len(a[~a.flag]) * 48
    inj["bright"] = inj.tag.isin(a.loc[a.snr >= 8, "tag"])
    return t, a, gold, current, inj


def calibrated():
    _, a, gold, current, inj = pilot()
    bright = inj[(inj.ew == 30) & inj.bright]
    return bool(
        gold[gold.flag].known.nunique() >= 3
        and current.flag.any()
        and len(a) >= 100
        and a.flag.mean() <= 0.02
        and bright.hit.mean() >= 0.50
    )


def benchmarks():
    t, a, gold, current, inj = pilot()
    for name in [
        "legacy_spectra.tsv",
        "pilot_spectra.tsv",
        "pilot_scores.csv",
        "pilot_injections.csv",
    ]:
        print(name, sha(D / name))
    m = t[t["sample"] != "comparison"]
    cols = [
        "known",
        "telescope",
        "key",
        "eligible",
        "snr",
        "sum_ew",
        "score",
        "wing",
        "flag",
        "strict",
    ]
    print(m[cols].sort_values(["known", "key"]).round(2).to_string(index=False))
    print(
        "legacy",
        gold.loc[gold.flag, "known"].nunique(),
        "of",
        gold.known.nunique(),
        "current",
        current.flag.sum(),
        "of",
        len(current),
    )
    if len(a):
        print(
            "control alert interval",
            len(a),
            a.flag.sum(),
            binomtest(int(a.flag.sum()), len(a)).proportion_ci(),
        )
    for d in OFFSETS:
        if not d:
            continue
        print(d, *[a[f"offset{d:+.0f}_{key}"].sum() for key in ["eligible", "flag"]])
    rng = np.random.default_rng(24807)
    for (level, bright), v in inj.groupby(["ew", "bright"]):
        per = v.groupby("tag").hit.mean().to_numpy()
        limits = np.quantile(rng.choice(per, (4000, len(per))).mean(1), [0.025, 0.975])
        print(
            level,
            "SNR>=8" if bright else "3<=SNR<8",
            len(per),
            sum(v.hit),
            len(v),
            np.round([per.mean(), *limits], 3),
        )
    print("calibrated", calibrated())


def survey():
    assert calibrated()
    t = result("survey")
    print("survey", len(t), t.eligible.sum(), t.flag.sum())
    for key in ["survey_spectra.tsv", "survey_scores.csv"]:
        print(key, sha(D / key))
    for d in OFFSETS:
        if not d:
            continue
        k = f"offset{d:+.0f}"
        print(d, t[k + "_eligible"].sum(), t[k + "_flag"].sum())
    print(
        t.loc[
            t.flag,
            [
                "tag",
                "source_id",
                "sdss_id",
                "telescope",
                "snr",
                "sum_ew",
                "score",
                "wing",
                "strict",
            ],
        ]
        .sort_values("score", ascending=False)
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    {"pilot": benchmarks, "survey": survey}[sys.argv[1]]()
