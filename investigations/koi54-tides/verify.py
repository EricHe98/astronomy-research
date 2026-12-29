"""Read the compact inputs and replay all comparisons without archive access."""

import argparse
import csv
from pathlib import Path

import numpy as np

from measure import P, blind, fit, se, wrap
from obtain import QSETS, load
from physical import color, compare, competing, opposition, predict, pulses, seasonal_reference
from tests import batches, summary


def ledger(data, write):
    rows = list(summary(data))
    name = Path("seasons.csv")
    if write:
        with name.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[-1]), lineterminator="\n")
            w.writeheader()
            for row in rows:
                w.writerow(
                    {
                        k: v if isinstance(v, str) else round(float(v), 8)
                        for k, v in row.items()
                    }
                )
    with name.open(newline="") as f:
        old = list(csv.DictReader(f))
    assert len(old) == len(rows) == 13
    for u, v in zip(old, rows):
        assert u["window"] == v["window"]
        for k in list(v)[1:]:
            np.testing.assert_allclose(
                float(u[k]),
                v[k],
                rtol=1.0e-6,
                atol=2.0e-7,
                err_msg=u["window"] + " " + k,
            )
    return rows


def stats(rows):
    d = {k: np.array([v[k] for v in rows]) for k in rows[0]}
    t, p, a, sp, sa = [d[k] for k in ("t", "beat", "ratio", "e_phase", "e_ratio")]
    for row in rows:
        print(
            row["window"],
            [
                round(float(row[k]), 5)
                for k in ("beat", "e_phase", "ratio", "e_ratio", "opposition")
            ],
            row.get("null_pref"),
            row.get("drift_pref"),
            row.get("ratio_lower"),
        )
    mu = np.stack([d["constant"], d["literal"], d["trend"]], axis=1)
    for key in ["beat", "min_phase", "max_phase", "sap_beat"]:
        scores = ((d[key][:, None] - mu) / sp[:, None]) ** 2
        print(
            key,
            "later-pair scores",
            scores[10:].sum(0),
            "collapsed",
            scores[10] + scores[11:].mean(0),
        )
    for ix in (
        slice(0, 8),
        slice(8, None),
        [8, 10, 11, 12],
        [8, 9, 10, 11],
        [8, 9, 10, 12],
    ):
        print(
            "phase",
            compare(t[ix], p[ix], sp[ix]),
            "amplitude",
            compare(t[ix], a[ix], sa[ix]),
        )
    for n in range(-2, 3):
        test = compare(t, p + n * (np.arange(len(t)) >= 8), sp)
        print("extra beat cycles, straight trend score", n, test[-1])
        if n:
            assert test[-1] > 4500
    for key in ("ratio", "max_ratio", "sap_ratio"):
        print(
            key,
            "constant-ratio loss after 2021",
            np.sum(((d[key][10:] - 0.77211) / sa[10:]) ** 2),
            "largest fitted ratio",
            max(d[key][10:]),
        )
    solutions = competing(t, p, a, sp, sa)
    print("unresolved", solutions)
    np.testing.assert_allclose([v[0] for v in solutions], [21.38, 7.17], atol=0.03)
    tone = solutions[0]
    print("fixed-gain split (/d), amplitudes scaled by A90 (ppm)",
          tone[5]/365.25, np.hypot(tone[1], tone[2])*291.2, np.hypot(tone[3], tone[4])*291.2)
    np.testing.assert_allclose(tone[5]/365.25, 6.799e-5, atol=1.e-7)
    return d


def controls(data):
    k = fit(np.vstack([data[f"K{i}"] for i in range(18)]))
    with np.load("curves.npz") as z:
        for mode in (True, False):
            gain, mixed = color(z, mode, absolute=True)
            print("Fractional area/temperature response, 9:1 mixtures", gain, mixed)
            assert .80 < mixed.min() < mixed.max() < .88

    def residual(m):
        v = m[:2] * np.exp(2j*np.pi*m[2:4])
        return v[1] - k[5]*np.exp(2j*np.pi*k[4])*v[0]

    with open("products.csv", newline="") as f:
        crowd = [float(m["crowdsap"]) for m in csv.DictReader(f) if m["id"].startswith("T")]
    assert len(crowd) == 9 and round(min(crowd),3)==.983 and round(max(crowd),3)==.990
    for pair, expected in zip(QSETS[2:], [.484, .397, .389], strict=True):
        m, q, n = [fit(np.vstack([data[tag + str(i)] for i in pair])) for tag in "TQN"]
        # Full neighbor light accepted, relative to full target light.
        leak = abs(residual(n))*10**(-.4*(12.0522-8.26636))
        print(pair, "T/K amplitudes", m[:2]/k[:2], "QLP r (target, neighbor)", q[5], n[5],
              "target difference and neighbor scale (ppm)", abs(residual(m)), leak)
        assert abs(q[5] - expected) < .001 and 113 < abs(residual(m)) < 126 and 13 < leak < 15


def checks(data, d):
    k = np.vstack([data[f"K{i}"] for i in range(18)])
    assert len(k) == 40988
    for z in (k[k[:, 4] < 9], k[k[:, 4] >= 9]):
        freq = blind(z)
        print("blind", freq)
        assert max(abs(freq - [2.152855, 2.176809])) < 0.002
        phi = wrap(z[:, 0] / P)
        bins = np.arange(-0.025, 0.026, 0.002)
        peak = bins[np.nanargmax([np.median(z[abs(phi - t) < 0.001, 1]) for t in bins])]
        assert abs(peak) < 0.02
    assert np.min(d["A90"][8:9] / d["e90"][8:9]) > 5 and d["A91"][8] > 5 * d["e91"][8]
    assert np.allclose(fit(k)[4:], [0.02620, 0.77211], atol=1.0e-5)
    assert abs(np.polyfit(d["t"][:8], d["beat"][:8], 1)[0] - 2.8938132e-5) < 2.0e-9
    np.testing.assert_allclose(
        d["beat"][8:], [0.12374, 0.15756, 0.20985, 0.22623, 0.22171], atol=0.00002
    )
    np.testing.assert_allclose(
        d["ratio"][8:], [0.55584, 0.47862, 0.46194, 0.46016, 0.45011], atol=0.00002
    )
    for key in ["beat", "sap_beat", "min_phase", "max_phase"]:
        z = d[key][10:]
        loss = (
            (z[:, None] - np.stack([d["constant"], d["literal"], d["trend"]], 1)[10:])
            / d["e_phase"][10:, None]
        ) ** 2
        assert ((loss[:, 0] - loss[:, 1]) > 0).sum() >= 2
        assert (loss[:, 0] - loss[:, 1]).sum() > 9
        if key == "beat":
            np.testing.assert_allclose(loss.sum(0), [169.365, 8.731, 18.241], atol=0.01)
    for raw in (True, False):
        z = pulses(data, raw)
        print("pulse centers and RMS", raw, z.round(3))
        assert len(z) == 4 and max(abs(z[:, 3])) < 0.09 and np.all(z[:, 5] < z[:, 6])
    # Retrospective time splits. Compare the same three later pairs with
    # the model trained through Kepler, then with 2019 added.
    v = [d[key] for key in ("t", "beat", "ratio", "e_phase", "e_ratio")]
    t, p, a, sp, sa = v
    for stop, costs in [(8, [27.51]), (9, [64.23, 19.49])]:
        models = competing(*(x[:stop] for x in v), vary_response=stop > 8)
        for sol, expected in zip(models, costs, strict=True):
            amp, phase = predict(sol, t, np.arange(len(t)) >= 8)
            loss = ((amp - a) / sa) ** 2 + (wrap(phase - p) / sp) ** 2
            print(
                "close tone",
                stop,
                "training windows",
                sol,
                "later ratio",
                amp[10:],
                "phase",
                phase[10:],
                "loss",
                loss[10:].sum(),
            )
            np.testing.assert_allclose(loss[10:].sum(), expected, atol=0.05)
    with np.load("curves.npz") as packed:
        for en in (True, False):
            factors, limit = color(packed, en)
            print("color sensitivities", en, factors, limit)
            assert limit > 0.8
    for tag, group in [("S", [14, 15]), *(("Q", u) for u in QSETS)]:
        trial = np.vstack([data[tag + str(i)] for i in group])
        print(tag, group, fit(trial)[4:], se(trial)[4:])
    for key, m in list(batches(data))[8:]:
        result = opposition(m)
        print(key, "trough", result.round(4))
        if m[0, 4] >= 54:
            assert result[5] > 1000 and result[-2] - result[-1] > 0.17
    for key, m in data.items():
        if key.startswith("T"):
            print(key, fit(m)[4:].round(4))
    print("PASS — 18 Kepler quarters, 9 TESS sectors, 13 windows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--audit",
        action="store_true",
        help="also compare alternate extractions and pulse centers",
    )
    args = parser.parse_args()
    data = load()
    # Four roll orientations, with diagnostics on aperture and corrected light.
    for raw in (False, True):
        for clean in (True, False):
            table = seasonal_reference(data, raw, clean)
            np.testing.assert_array_equal(table[:, :2], [[4,12], [5,13], [2,14], [3,15]])
            assert np.all(table[:, 3:] < 0)
            if clean:
                expected = [-3.629, -2.433] if raw else [-3.600, -2.064]
                np.testing.assert_allclose(np.median(table[:, 3:], axis=0), expected, atol=.002)
            print("Same channel Q, Q, heartbeat %, normalized 90 %, 91 %", raw, clean,
                  table.round(3), sep="\n")
    r = ledger(data, args.write)
    d = stats(r)
    controls(data)
    if args.audit:
        checks(data, d)
    else:
        print("PASS — verified 13 windows and scores")
