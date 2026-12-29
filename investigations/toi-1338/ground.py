"""LCO z-short photometry from public ExoFOP files. No TESS photons."""

import numpy as np

from score import dump, load
from transits import ACC, IMPACT, profile

FILES = [1014577, 1014588, 1029136, 1082522, 1082533]
MEAS = [1014584, 1014595, 1029136, 1082529, 1082540]
NOTES = [1014585, 1014596, 1029137, 1082530, 1082541]
# Time, nominal duration, transit position index (2024 has a separate geometry).
CLOCKS = [(3648.6132, 10.06, None), (3744.4534, 7.84, 10), (4025.5927, 6.31, 13)]
GROUPS = [[0, 1], [2], [3, 4]]


def acquire():
    import hashlib

    from obtain import fetch

    files = {}

    def get(i):
        p = fetch("exo" + str(i), "https://exofop.ipac.caltech.edu/tess/get_file.php", {"id": i})
        files[str(i)] = hashlib.sha256(p.read_bytes()).hexdigest()
        return p

    visits = []
    for id, meta, note in zip(FILES, MEAS, NOTES):
        get(note)
        h = get(meta).open().readline().strip().split("\t")
        cad = np.loadtxt(get(meta), skiprows=1, usecols=[h.index("EXPTIME")], delimiter="\t")
        assert abs(np.nanmedian(cad) - 90) < 0.1
        cols = (
            None
            if id != 1029136
            else [h.index(k) for k in ("BJD_TDB", "rel_flux_T1", "rel_flux_err_T1", "AIRMASS")]
        )
        v = np.loadtxt(get(id), skiprows=1, delimiter="\t", usecols=cols)
        assert np.isfinite(v).all() and np.all(np.diff(v[:, 0]) > 0) and np.min(v[:, 2]) > 0
        v[:, 0] -= 2457000
        v[:, 1:3] /= np.median(v[:, 1])
        visits.append(v.tolist())
    return {"visits": visits, "sha": files}


def kernel(t, center, duration, i):
    # Weaker limb darkening in z than in TESS, with common 90 s exposures.
    k = 0.0525
    b, curve = (0.403, -0.178) if i is None else (IMPACT[i], ACC[i])
    dt = t[:, None] - center + np.arange(-1, 2) * 30 / 86400
    X = dt * (1 + curve * dt / 2) * 48 * np.sqrt((1 + k) ** 2 - b * b) / duration
    z, y = profile(k, 0.30, 0.05)
    return np.interp(np.sqrt(X * X + b * b), z, y, right=0).mean(axis=1) / np.interp(b, z, y)


def system(visit, mode, red=0.5, shift=0):
    t, y, e, *cov = np.asarray(visit).T
    y = (y - 1) * 1000
    e = e * 1000
    x = (t - t.mean()) / np.ptp(t)
    X = np.vander(
        x, 1 + {"constant": 0, "linear": 1, "quadratic": 2, "supplied": 0}[mode], increasing=True
    )
    if mode == "supplied":
        X = np.column_stack([X, *[(c - np.mean(c)) / np.std(c) for c in cov]])
    block = np.floor((t - t[0]) * 48 + shift)
    C = np.diag(e**2) + red**2 * np.equal.outer(block, block)
    W = np.linalg.inv(np.linalg.cholesky(C))
    q = np.linalg.qr(W @ X)[0]
    P = W - q @ (q.T @ W)
    return t, P, y, X, W


def point(systems, center, duration, i):
    yy = []
    hh = []
    for t, P, y, _, _ in systems:
        yy.append(P @ y)
        hh.append(P @ kernel(t, center, duration, i))
    y, h = np.concatenate(yy), np.concatenate(hh)
    depth = max(0, -h @ y / max(h @ h, 1e-12))
    return np.sum((y + depth * h) ** 2), depth


def compare(record, subset, event, mode="linear", red=0.5, shift=0):
    clock, duration, i = CLOCKS[event]
    lco = record["ground"]["visits"]
    systems = [system(lco[k], mode, red, shift) for k in subset]
    base = point(systems, clock, duration, i)
    if i is not None:
        fit = record["89" if event == 1 else "98"]["fits"]["sap"]
        late = point(systems, fit["mid"], fit["h"], i)
        equal = point(systems, fit["mid"], duration, i)
    else:
        late = equal = base
    grid = np.arange(-288, 289, 2)
    prof = np.array([point(systems, clock + u / 1440, duration, i) for u in grid])
    j = np.argmin(prof[:, 0])
    support = grid[prof[:, 0] <= prof[j, 0] + 1]
    return np.array(
        [
            base[0] - late[0],
            base[0] - equal[0],
            base[1],
            late[1],
            grid[j],
            support[0],
            support[-1],
            prof[j, 1],
            base[0],
            late[0],
        ]
    )


def run(record):
    for event, sites in enumerate(GROUPS):
        for group in [[j] for j in sites] + [sites] if len(sites) > 1 else [sites]:
            for mode in ["constant", "linear", "quadratic", "supplied"]:
                print(group, mode, np.round(compare(record, group, event, mode), 2))
    for red, shift in [(0, 0), (0.5, 0.5), (1, 0)]:
        print(red, shift, np.round(compare(record, [3, 4], 2, red=red, shift=shift), 2))


if __name__ == "__main__":
    r = load("test.json.gz")
    r["ground"] = acquire()
    run(r)
    dump("test.json.gz", r)
