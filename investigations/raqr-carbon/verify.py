"""Cache-free checks. No FITS reader or network dependency."""

import argparse
import csv
import io
import json
from pathlib import Path

import numpy as np

from checks import (
    acq,
    aperture,
    carbon_control,
    extra_light,
    grouped,
    nulls,
    nuv,
    projection,
    slitless,
    transverse,
)
from legacy import TEST, calibrate, samples, stat
from spectra import inject, metrics, stress

CAM = ["ie8703010", "ieaoa1020", "iew9010g0"]
YEARS = ["24", "25"]
RATS = [1.20966, 0.88237]


def pointing(log, name):
    rows = log[name + "_jif.fits"]["frames"]
    assert all(r["GUIDEACT"] == "FINE LOCK" and r["NLOSSES"] == 0 for r in rows)
    return np.mean([[r["RA_AVG"], r["DEC_AVG"]] for r in rows], axis=0)


def offset(log, a, b):
    delta = (pointing(log, b) - pointing(log, a)) * 3600
    delta[0] *= np.cos(np.deg2rad(15.285))
    return delta, np.linalg.norm(delta)


def score(d, yr):
    return np.array([metrics(d[yr + "C" + str(i)])[1] for i in range(1, 5)])


def ledger(d):
    fp = io.StringIO()
    out = csv.writer(fp, lineterminator="\n")
    out.writerow(
        [
            "year",
            "ion",
            "position",
            "short_or_blend",
            "long",
            "short_over_long",
            "formal_ratio_se",
            "wing_fraction_difference",
            "wing_ratio",
            "middle_ratio",
            "max_fraction_0p60A",
            "max_fraction_17rows",
            "side_fraction_17rows",
        ]
    )

    def row(*v):
        out.writerow(
            [format(x, ".5f") if isinstance(x, (float, np.floating)) else x for x in v]
        )

    for yr in YEARS:
        for k in ["C", "O", "N", "Si"]:
            for pos in ["", "1", "2", "3", "4"] if k == "C" else [""]:
                a, r, e = metrics(d[yr + k + pos], k)
                row("20" + yr, k, pos or "sum", *a[:2], r[0], e[0], *r[1:], "", "", "")
    for yr in ["24", "26"]:
        for k in (1, 2):
            for pos in ("", "1", "4"):
                name = yr + "n" + str(k) + pos
                a = nuv(d[name], k)[0]
                tr = transverse(d[name + "sky"], k)[0][1:] if pos else ("", "")
                row(
                    "20" + yr,
                    "CIII]" if k == 1 else "CII] blend",
                    pos or "sum",
                    a[0],
                    "",
                    "",
                    "",
                    "",
                    "",
                    "",
                    a[3],
                    *tr,
                )
    return fp.getvalue()


def far(d, log):
    errors = []
    for j, yr in enumerate(YEARS):
        assert log[["lf7801060", "lf7851060"][j] + "_x1dsum.fits"]["seconds"] > 970
        spec = d[yr + "C"]
        a, r, e = metrics(spec)
        fp = score(d, yr)
        alt = np.array([metrics(spec, **cfg)[1] for cfg in stress()])
        np.testing.assert_allclose(r[0], RATS[j], atol=0.0001)
        assert np.all((fp[:, 0] - 1) * (-1) ** j > 0)
        assert np.all((alt[:, 0] - 1) * (-1) ** j > 0)
        assert (r[1] > 0.04) == (j == 0) and r[3] < 1
        aperture_test = aperture(d, yr)
        print("year", yr, "C IV", a[:2].round(3), r.round(4), "formal", e.round(4))
        print("reduction range", alt.min(axis=0).round(4), alt.max(axis=0).round(4))
        print("count ratios, rows 1..4", aperture_test.round(3))
        print("cross-dispersion medians", slitless(d, yr).round(2))
        print(
            "O stress, shifted range, O-centered ratio", carbon_control(d, yr).round(4)
        )
        assert np.all((aperture_test[[0, 1, 3]] - 1) * (-1) ** j > 0)
        bg = [(int(k[4:]), d[k]) for k in d.files if k.startswith(yr + "bg")]
        z = inject(spec, bg)
        assert len(np.unique(z[:, 0])) == 10 and len(z) == 1280
        for ratio in [0.6, 1, 1.21, 2]:
            t = z[z[:, 2] == ratio]
            print(
                "injected",
                ratio,
                "count with R>1.10, R>=2024, R<=2025",
                *(
                    int(np.sum(b))
                    for b in (t[:, 5] > 1.10, t[:, 5] >= RATS[0], t[:, 5] <= RATS[1])
                ),
            )
        err = z[z[:, 2] == 1, 5:].std(axis=0)
        print("control SD", err.round(4))
        if not j:
            first = err
        se = np.sqrt(e[0] ** 2 + fp[:, 0].std(ddof=1) ** 2 + max(first[0], err[0]) ** 2)
        errors.append(se)
        print("combined scale", se, "from unity", (r[0] - 1) / se)
        for k in ["O", "N", "Si"]:
            u = np.array([metrics(d[yr + k], k, **cfg)[1] for cfg in stress()])
            print(k, u[0].round(3), u[:, 0].min().round(3), u[:, 0].max().round(3))
    np.testing.assert_allclose(errors, [0.0663, 0.0665], atol=0.0003)
    assert 1 < (1 - RATS[1]) / errors[1] < 2
    print(
        "visit difference / scale (quadrature and additive)",
        (RATS[0] - RATS[1]) / np.array([np.linalg.norm(errors), sum(errors)]),
    )
    print(
        "pointing offsets",
        offset(log, "lf7801060", "lf7851060"),
        offset(log, "lf7801010", "lf7852010"),
    )
    assert log["lf7852060_x1dsum.fits"]["rows"] == 0
    for fn, x in log.items():
        if fn.startswith("lf7852060_") and "seconds" in x:
            assert x["seconds"] == 0
    assert log["lf7852060_x1dsum4.fits"]["source"] == "lf7852vfq"


def near(d):
    for wave in (1921, 2410):
        a = d["monitor"]
        x = a[a[:, 1] == wave]
        assert np.array_equal(x[:, 3], x[:, 4:].sum(axis=1))
        assert len(x) == 6 and np.all(x[:, 3] > 8e4)
        y = np.array(
            [np.max(np.convolve(row[4:], np.ones(17), "valid")) / row[3] for row in x]
        )
        print(
            wave,
            "G191-B2B shape range",
            y.min(),
            y.max(),
            "flux ratio",
            x[:, 2].max() / x[:, 2].min(),
        )
        assert np.ptp(y) < 0.01 and x[:, 2].max() / x[:, 2].min() < 1.05
    for k in [1, 2]:

        def read(yr, fp="", k=k):
            return d[f"{yr}n{k}{fp}"]

        a, b = [nuv(read(y), k)[0] for y in [24, 26]]
        np.testing.assert_allclose(b[0] / a[0], [2.894, 2.265][k - 1], atol=0.002)
        fraction, bounds, wide = grouped(d, k)
        print(
            "near",
            k,
            "flux, formal, baseline, fraction, location",
            a.round(4),
            b.round(4),
        )
        print(
            "ratio and luminosity at 260 pc in solar units",
            b[0] / a[0],
            4
            * np.pi
            * (260 * 3.08567758e18) ** 2
            * 1e-14
            / 3.828e33
            * np.array([a[0], b[0]]),
        )
        print(
            "shape ranges",
            fraction.round(4),
            "flux ratios",
            bounds.round(4),
            wide.round(4),
        )
        print(
            "selective gain, blurred fraction, required broadening",
            np.round(nulls(d, k), 4),
        )
        assert fraction[0, 1] < fraction[1, 0] and wide[0] > 2
        assert nulls(d, k)[2] > 1
        mix = extra_light(d, k, wide[1])
        print("width, position, point standard max, extra-light minima at nominal/high ratio")
        print(mix.round(5))
        expected = ([[.8204, .8125], [.8315, .8212]], [[.9056, .8839], [.9002, .8779]])
        np.testing.assert_allclose(mix[2:4, 3:], expected[k - 1], atol=.0001)
        if k == 2:
            assert np.all(mix[2:4, 4] > mix[2:4, 2])
            assert np.all(mix[[0, 1, 4, 5], 4] < mix[[0, 1, 4, 5], 2])
        for fp in [1, 4]:
            x, y = [d[f"{yr}n{k}{fp}sky"] for yr in [24, 26]]
            for w in [28, 45]:
                a, b = [transverse(im, k, w)[0] for im in (x, y)]
                print(
                    "position",
                    fp,
                    "half-height",
                    w,
                    "count ratio",
                    round(b[0] / a[0], 4),
                    "core & continuum changes",
                    np.round((b - a)[1:], 4),
                )
                assert b[1] - a[1] > 0.05 and b[0] / a[0] > 1.9
                for n in [13, 21]:
                    assert transverse(y, k, w, n)[0][1] > transverse(x, k, w, n)[0][1]
            gross = [nuv(read(yr, fp), k, counts=True)[0][0] for yr in [24, 26]]
            print("gross ratio", gross[1] / gross[0])
    for j in [0, 1]:
        a, b = [acq(d[f"{y}acq{j}"])[0] for y in [24, 26]]
        print(
            "acquisition",
            j,
            "rates",
            a[0].round(2),
            b[0].round(2),
            "ratio",
            (b[0] / a[0]).round(2),
        )
        assert np.all(b[:, 2:] / a[:, 2:] > 1.8)


def historical(d, log):
    with open("targets.csv", encoding="utf8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 36 and sum(r["dataRights"] != "PUBLIC" for r in rows) == 6
    old = {}
    for row in rows:
        name = row["obs_id"]
        if row["instrument_name"] != "SWP":
            continue
        old[name] = []
        for i in range(23 if name in TEST else 1):
            a = d[name + str(i)]
            old[name].append((a[0], a[1], a[2:770], a[770:]))
        a = stat(*samples(old[name][0]))
        print(
            name,
            a.round(3),
            "ratio" if min(a) > 0 else "undetected",
            round(a[0] / a[1], 4) if min(a) > 0 else "",
        )
    assert len(old) == 7
    z = calibrate(old)
    np.testing.assert_allclose(z[:, 0, 2], [0.3831, 0.9329], atol=1e-4)
    for k in ["z12c0106t", "z12c010fm"]:
        w, y, _e, q = d[k]
        print(
            k,
            "original and reduced sideband",
            stat(w, y, q),
            stat(w, y, q, limits=(1542, 1555)),
        )
    assert all(682 <= v["peak"] <= 688 for k, v in log.items() if k.startswith("z12c"))
    for n in CAM:
        a = projection(d[n], log[n])[0]
        print(
            n,
            "strip, second peak, peak electrons, holes",
            a,
            "aperture check",
            [
                round(float(projection(d[n], log[n], radius=j)[0][0]), 4)
                for j in [1.0, 1.15, 1.35]
            ],
        )
        assert a[2] < 16000 and a[3] == 0
    assert abs(a[0] - 0.7846) < 0.001 and a[1] == 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--audit",
        action="store_true",
        help="include historical challenges and WFC3 projections",
    )
    opt = parser.parse_args()
    with np.load("spectra.npz") as d:
        log = json.loads(str(d["headers"]))
        value = ledger(d)
        if opt.write:
            Path("ledger.csv").write_bytes(value.encode())
        assert Path("ledger.csv").read_text() == value
        far(d, log)
        near(d)
        if opt.audit:
            historical(d, log)
    print(
        "PASS. C IV persistence failed. Brighter and more concentrated near-UV emission reproduced in both settings."
    )


if __name__ == "__main__":
    main()
