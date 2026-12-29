"""Offline replay of the six visits from small, unresampled spectrum extracts."""

import argparse
import hashlib
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from numpy.testing import assert_allclose as close

HERE = Path(__file__).resolve().parent
PIXELS = HERE / "windows.npz"


def cutouts(doc):
    """Use the same FITS readers and check each contributing file before slicing."""
    from gas_source import DAILY, DESI, LABELS, OLD, P, S, sha, sources, spectra

    inputs = [S / sources(k)[0] for k in OLD] + [P / "lamost.fits", P / DESI]
    inputs += [P / name for name, *_ in DAILY]
    for src in inputs:
        assert sha(src) == doc["input_sha256"][src.name], src
    out = {}
    for name, data in zip(LABELS, spectra(), strict=True):
        w = data[0]
        use = (w > 7650) & (w < 9500)
        for line in (3934.777, 5877.25, 6564.62):
            use |= abs(w - line) < 55
        out[name] = np.stack([col[use] for col in data])
        assert np.array_equal(out[name][3], data[3][use])
    return out


def hydrogen(data, floor, width=650, degree=2):
    """Net deficit on the hydrogen grid, signed emission in equivalent Å."""
    from gas_measure import region
    from gas_models import C, H, P14

    lines = np.array([H[1], P14, H[2]])  # Pa15, Pa14, Pa13
    r = region(data, centers=np.sort(np.r_[H, P14]), degree=degree, exclude=27)
    # Intersect actual usable velocity coverage. An unmeasured Pa14 pixel
    # must never be treated as a zero in one line but kept in the other two.
    lo = C * (r["lo"] / lines[:, None] - 1)
    hi = C * (r["hi"] / lines[:, None] - 1)
    v = np.unique(np.clip(np.r_[lo.ravel(), hi.ravel(), -width, width], -width, width))
    mid = (v[1:] + v[:-1]) / 2
    hit = (mid >= lo[:, :, None]) & (mid < hi[:, :, None])
    good = hit.any(axis=1).all(axis=0)
    dw = np.diff(v) * good
    a = (hit @ dw) * (lines / C)[:, None]
    d = np.array([.5, -1., .5]) @ a
    return d @ r["y"], floor * np.sqrt(d @ r["cov"] @ d), dw.sum() / (2 * width)


def profiles(data, i, reference):
    """Replay each main best-fit search at its archived final Sobol depth."""
    from gas_models import LSF, MODELS, compare, qmc, windows

    r = windows(data)
    fits = {}
    for key in MODELS:
        draw = qmc.Sobol(7, scramble=True, seed=2123+i).random_base2(reference[key]["power"])
        fit = compare(r, LSF[i], draw, key)
        close(fit["gain_chi2"], reference[key]["gain_chi2"], rtol=1e-6, atol=1e-6)
        if key in ("annulus", "triplet", "single", "paschen"):
            fit["prediction"] = compare(r, LSF[i], draw, key, predict=True)
        fits[key] = fit
        del draw
    return fits


def check(doc, inputs, refit):
    from evidence import visit
    from gas_models import LABELS, pool

    assert list(inputs) == LABELS == list(doc["epochs"])
    survey = doc["survey"]
    assert survey["usable"] == 16666 and len(survey["flags"]) == 17
    assert survey["flags"][5]["source_id"] == "2651256614304360576"
    main = doc["profiles"]["main"]
    for sample, years in doc["subsets"].items():
        group = {k: v for k, v in main["epochs"].items() if int(k[-4:]) in years}
        close(pool(group)["delta_chi2"], main[sample]["delta_chi2"], atol=2e-5)

    print("Visit, fixed score, total EW ± error, Pa14 deficit ± error, common fraction, range")
    rows = []
    for i, (name, data) in enumerate(inputs.items()):
        ref = doc["epochs"][name]
        fit = profiles(data, i, main["epochs"][name]) if refit else None
        result = visit(data, fit)
        for field in ("members", "ew", "err", "total", "full_error", "empirical_score",
                      "alternatives", "helium", "halpha", "pa14", "contrast"):
            close(result[field], ref[field], rtol=1e-6, atol=1e-7, err_msg=name + " " + field)
        for field in ("ew_A", "sigma_A", "upper3_A"):
            close(result["ca_k_absorption"][field], ref["ca_k_absorption"][field], rtol=1e-6)
        for measured, original in zip(result["bins"], ref["bins"], strict=True):
            close(measured, np.asarray(original)[:, :8 if refit else 4], rtol=1e-6, atol=1e-7)
        grid = np.array([hydrogen(data, result["scatter_floor"], w, n)
                         for w in (550, 650, 700) for n in (1, 2, 3)])
        rows.append(grid[4])
        print(name, np.round([result["empirical_score"], result["total"], result["full_error"],
                              *grid[4], grid[:, 0].min(), grid[:, 0].max()], 3), flush=True)
    close(np.array(rows)[[1, 3, 4]], [[8.5505, 2.6292, 1], [8.2471, 2.1388, .8713],
                                      [6.1413, 2.8684, 1]], atol=.0001)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profiles", action="store_true", help="also refit the six profile families")
    parser.add_argument("--archive", action="store_true", help="compare cutouts to local original FITS")
    args = parser.parse_args()
    doc = json.loads((HERE / "evidence.json").read_text(encoding="utf-8"))
    assert hashlib.sha256(PIXELS.read_bytes()).hexdigest() == (
        "ea016c396de8b94e26ebc167cca9cb0684b93affc74b97ffd525b020f23b64a9"
    )
    if not __debug__:
        raise RuntimeError("Run without -O so all checks execute.")
    with TemporaryDirectory() as scratch, np.load(PIXELS, allow_pickle=False) as inputs:
        if args.archive:
            for name, arr in cutouts(doc).items():
                # Sloan log wavelengths can differ by a final bit after 10**x.
                close(arr[0], inputs[name][0], atol=2e-10, rtol=0)
                np.testing.assert_array_equal(arr[1:], inputs[name][1:])
        else:
            # Historical archive modules create empty directories during import.
            os.environ["J2307_CACHE"] = scratch
        check(doc, inputs, args.profiles)
    from figure import draw

    draw()
    print("PASS: six native-pixel spectra, continuum tests, hydrogen challenge and figure")


if __name__ == "__main__":
    main()
