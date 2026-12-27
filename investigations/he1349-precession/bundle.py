"""Build the published line-window bundle from the ESO archive or read it offline."""

import json
from pathlib import Path

import numpy as np
from archive import download, fetch
from astropy.io import fits
from windows import reduce

HERE = Path(__file__).resolve().parent
BUNDLE = HERE / "lines.npz"


def rebuild(dest):
    # This script is for a full retrospective replay, including the test data.
    spectra = {}
    headers = []
    provenance = set()
    for group, total in [("old", 8), ("control", 8), ("bridge", 4), ("new", 15), ("reserve", 4)]:
        d = download(group)
        assert len(d) == total
        for r in d.itertuples():
            h, a = reduce(r)
            header = fits.getheader(fetch(r))
            if group == "bridge":
                ids = [header[key] for key in header if key.startswith("PROV")]
                assert len(ids) == header["NCOMBINE"] and not provenance.intersection(ids)
                provenance.update(ids)
                h["frames"] = len(ids)
            w, f, e, q = a
            i = len(headers)
            headers.append(h)
            # Store wavelength offsets, exact normalized arrays and masks.
            x = np.rint(w * 1e5).astype(np.int32)
            assert np.array_equal(x / 1.0e5, w)
            spectra[f"w{i}"] = np.diff(x, prepend=np.int32(0))
            for k, x in [("f", f), ("e", e), ("q", q)]:
                small = x.astype(np.int32 if k == "q" else np.float32)
                spectra[f"{k}{i}"] = small if np.array_equal(x, small, equal_nan=True) else x
    assert len(provenance) == 67
    from nods import extract

    meta, profiles = zip(*extract())
    spectra["nodmeta"] = json.dumps(meta, allow_nan=False)
    spectra["nods"] = np.stack(profiles)
    with Path(dest).open("xb") as fp:
        np.savez_compressed(fp, meta=json.dumps(headers, allow_nan=False), **spectra)


def read(src=BUNDLE):
    rows = []
    with np.load(src, allow_pickle=False) as f:
        for i, h in enumerate(json.loads(str(f["meta"]))):
            w = np.cumsum(f[f"w{i}"]) / 1.0e5
            rows.append((h, np.vstack([w] + [f[f"{k}{i}"] for k in "feq"])))
    return rows


def read_nods(src=BUNDLE):
    with np.load(src, allow_pickle=False) as f:
        return list(zip(json.loads(str(f["nodmeta"])), f["nods"]))
