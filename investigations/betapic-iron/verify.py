"""Cache-free numerical replay. Run here with NumPy and SciPy."""

import argparse
import csv
import gzip
import hashlib

import numpy as np

import checks as c
import measure as m


def data():
    with np.load("profiles.npz", allow_pickle=False) as f:
        d = dict(f)
    return d


def digest(d):
    # Compare array semantics, not ZIP times. The manifest and extraction hashes
    # refer to the original wavelength, flux and (if present) mask, before sampling.
    h = hashlib.sha256()
    for key in sorted(d):
        a = d[key]
        h.update(key.encode())
        if a.dtype.kind in "US":
            h.update("\n".join(a.tolist()).encode("utf8"))
        else:
            a = np.array(a, dtype=a.dtype.newbyteorder("<"))
            if a.dtype.kind == "f":
                a[np.isnan(a)] = np.nan
            h.update(a.tobytes())
    return h.hexdigest()


def close(x, z, tol=0.0006):
    np.testing.assert_allclose(x, z, rtol=0, atol=tol)


def sample(d):
    with gzip.open("roster.csv.gz", "rt") as r:
        allrows = list(csv.DictReader(r))
    assert len(allrows) == len({r["dp_id"] for r in allrows}) == 9751
    assert sum(r["instrument_name"] == "HARPS" for r in allrows) == 9280
    entries = m.rows()
    assert len(entries) == len(set(d["sha"])) == 1287
    for k in ["night", "season", "t_exptime", "instrument_name", "dp_id", "stage"]:
        assert np.array_equal(d[k], np.array([r[k] for r in entries], dtype=d[k].dtype))
    assert (
        d["frame"] == np.where(d["instrument_name"] == "UVES", "TOPOCENT", "BARYCENT")
    ).all()
    assert d["flux"].shape == (1287, 8, 171)
    assert d["ncomb"].sum() == 5040
    assert np.isfinite(d["flux"][:, :2]).all()
    assert dict(zip(*np.unique(d["stage"], return_counts=True))) == {
        "cal": 495,
        "bridge": 248,
        "late": 225,
        "check": 247,
        "pair": 72,
    }
    h = m.filter_harps(d)
    assert (h["res"] == 115000).all()
    assert np.isfinite(h["flux"]).all() and len(np.unique(h["night"])) == 206
    assert len(np.unique(h["night"][h["stage"] == "late"])) == 7
    assert sum(c.status(d) == "offset") == 9 and sum(c.status(d) == "sep22") == 3
    assert (
        digest(d) == "61953eab0aae945ebcb97e670436d07a432ce526aad6c331f7a6513384c88134"
    )
    return h


def audit(d, h):
    null = m.calibrate(h)
    assert np.max(abs(null[:, 1, 0])) < 0.25 and np.min(null[:, 2, 0]) > 1.50
    c.footprint(h)
    c.width_check(h)
    c.calcium(h)
    p = c.common(d)
    close(p[:, 0, 0], [8.343, 4.513, 4.232])
    close(p[:, :, 0].mean(axis=1), [5.137, 4.208, 4.117])
    a = c.independent(d)
    close(a["UVES"][-1][:, 0], [5.692, 4.845, 4.187, 4.203, 3.892])
    close(a["FEROS"][-1][:, 0], [5.129, 4.191])
    close(c.recent(h), [1.191, 0.317, 0.973, 0.225])
    close(c.april(h), [4.1475, 0.8435, 3.8091, 0.9680, 1.5639, 0.5123])
    k, screen = c.columns(h)
    close(screen[0], [2.577, 1.505, .151, 76.527, .618, 6.192, .924, .965, 1.374], .001)
    close(screen[1:, 3], [39.670, 130.730], .001)
    assert screen[1, 5] > 5.92 and screen[2, 2] < .20
    close(k[:, 0], [2.601, 1.716, 1.702, 1.507], 0.001)
    r = c.rival(h)
    assert all(-0.18 < x[-1] < 0 for x in r.values())
    print(
        "PASS: ten alternate velocities, two-cloud injections, independent spectra and physical checks"
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    d = data()
    h = sample(d)
    y = h["flux"].astype(float)
    m.summarize(h)
    a, b = m.blocks(h, m.measure(y))
    close(a[:, :2], [[6.428, 1.677], [4.318, 1.405], [4.431, 1.069], [3.969, 0.935]])
    close(b[:, 0], [0.116, 0.36, 0.172, 0.386])
    dz, err, _ = c.sensitivity(h)
    close(dz[:, 0], [2.458, 1.403, 0.349])
    close(err[:, 0], [0.418, 0.434, 0.528])
    assert dz[1, 0] > 3 * err[1, 0] and dz[0, 1] > 2 * err[0, 1]
    matched = m.eras(h, m.matched(y))
    close(matched[:, 0], [6.499, 4.567, 4.799, 4.493])
    if args.audit:
        audit(d, h)
    print(
        f"PASS: 206 HARPS nights, 7 endpoint nights, {a[-1, 0]:.3f} mA against {a[:2, 0].mean():.3f} mA for halfway recovery"
    )


if __name__ == "__main__":
    main()
