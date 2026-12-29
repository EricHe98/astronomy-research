"""Independent H-band check on IRDIS beam-switched raw exposures."""

from obtain import C, download
import pandas as pd
import numpy as np
from concurrent.futures import ThreadPoolExecutor


def inventory(j):
    ob = [200376213, 200383696][j]
    q = f"select dp_id,dp_type,dp_tech,dp_cat,instrument,prog_id,ob_id,origfile,object,mjd_obs from dbo.raw where ob_id={ob} and instrument='SPHERE' order by mjd_obs"
    p = download(
        C / f"frames{j}.csv",
        "https://archive.eso.org/tap_obs/sync",
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
        b"dp_id",
    )
    d = pd.read_csv(p)
    return d[d.dp_type.isin(["OBJECT", "OBJECT,CENTER"])]


def raw(fid):
    return download(
        C / (fid.replace(":", "_") + ".fits"),
        "https://dataportal.eso.org/dataPortal/file/" + fid,
        {},
        b"\x1f\x9d",
    )


def fetch():
    d = pd.concat([inventory(j) for j in (0, 1)])
    assert len(d) == 159 and d.dp_id.is_unique
    with ThreadPoolExecutor(3) as pool:
        for i, p in enumerate(
            pool.map(raw, d.sort_values("dp_type", ascending=False).dp_id)
        ):
            if i % 10 == 0:
                print(i, p.name, flush=True)


def decode(p):
    from astropy.io import fits
    import io, subprocess, sys

    # The archive distributes Unix compress (.Z) streams.
    with p.open("rb") as fd:
        magic = fd.read(2)
    if magic == b"\x1f\x9d":
        cmd = (
            ["wsl", "-d", "Ubuntu-20.04", "--"] if sys.platform == "win32" else []
        ) + ["gzip", "-dc"]
        buf = io.BytesIO(subprocess.check_output(cmd, input=p.read_bytes()))
    else:
        buf = p
    with fits.open(buf) as h:
        return h[0].header.copy(), h[0].data.astype("f4")


def beams(a):
    # Both IRDIS beams record the same field. Extract before any derotation.
    from scipy.ndimage import median_filter

    raw = np.median(a, axis=0)
    cut = np.stack(
        [
            d[y - 90 : y + 91, 388:569]
            for y, d in zip([522, 512], np.split(raw, 2, axis=1))
        ]
    )
    med = median_filter(cut, (1, 3, 3))
    bad = ~np.isfinite(cut) | (
        abs(cut - med) > np.maximum(6 * np.sqrt(abs(med) + 25), 0.32 * abs(med))
    )
    return np.where(bad, med, cut)


def crops(j):
    d = inventory(j)
    out = []
    for row in d.itertuples():
        tag = row.dp_id.replace(":", "_")
        p = C / (tag + ".fits")

        path = C / (tag + ".npz")
        if not path.exists():
            h, a = decode(raw(row.dp_id))
            assert h["ESO OBS ID"] == row.ob_id and h["ESO DPR TYPE"] == row.dp_type
            np.savez_compressed(
                path,
                b=beams(a),
                t=row.mjd_obs,
                pa=h["ESO INS4 DROT2 POSANG"],
                wave=h.get("ESO OCS DPI H2RT STOKES", "center"),
                x=h["ESO INS1 DITH POSX"],
                y=h["ESO INS1 DITH POSY"],
            )
        with np.load(path) as h:
            out.append(
                [
                    row.dp_id,
                    h["t"].item(),
                    h["pa"].item(),
                    h["wave"].item(),
                    h["x"].item(),
                    h["y"].item(),
                    h["b"],
                ]
            )
    return pd.DataFrame(out, columns="id t pa wave x y b".split())


def centers(beams):
    from scipy.ndimage import gaussian_filter

    centers = []
    y, x = np.mgrid[-90:91, -90:91]
    for image in beams:
        peak = image - gaussian_filter(image, 4.0)
        cross = []
        for a, b in [(1, 1), (-1, -1), (1, -1), (-1, 1)]:
            r = np.hypot(x - 35 * a, y - 35 * b)
            k = r < 8
            w = np.maximum(peak[k] - np.percentile(peak[k], 75), 0)
            cross.append([np.average(x[k], weights=w), np.average(y[k], weights=w)])
        centers.append(np.mean(cross, axis=0))
    return np.array(centers)


def aligned(d):
    from scipy.ndimage import shift

    c = d[d.wave == "center"].copy()
    # Relative beam offset from the deformable-mirror satellite spots.
    pos = np.array([centers(b) for b in c.b])
    times = c.t.values
    res = []
    y, x = np.mgrid[-90:91, -90:91]
    r = np.hypot(x, y)
    m = (r > 17) & (r < 65)
    out = (r > 75) & (r < 88)
    for i, q in d[d.wave != "center"].iterrows():
        posq = np.array(
            [[np.interp(q.t, times, v) for v in b] for b in pos.transpose(1, 2, 0)]
        )
        a, b = [shift(z, -p[::-1], order=1) for z, p in zip(q.b, posq)]
        a -= np.median(a[out])
        b -= np.median(b[out])
        a /= a[m].sum()
        b /= b[m].sum()
        res.append((q.pa, q.wave, a - b, a + b))
    assert len(res) % 4 == 0
    cycles = []
    for i in range(0, len(res) - 3, 4):
        w = res[i : i + 4]
        assert len(set(q[0] for q in w)) == 1 and [q[1] for q in w] == [
            "Qplus",
            "Qminus",
            "Uplus",
            "Uminus",
        ]
        h = np.stack([q[2] for q in w])
        cycles.append(
            [
                w[0][0],
                0.5 * (h[0] - h[1]),
                0.5 * (h[2] - h[3]),
                np.mean([q[3] for q in w], axis=0),
            ]
        )
    return cycles


def blocks_for(cycles):
    """Sky-align independent modulator cycles. Return the unrotated complex azimuthal Stokes fields."""
    from scipy.ndimage import map_coordinates, gaussian_filter

    y, x = np.mgrid[-64:65, -64:65]
    sky = np.arctan2(-x, y)
    radius = np.hypot(x, y)
    blocks = []
    for pa in sorted(set(c[0] for c in cycles)):
        theta = sky - np.deg2rad(pa - 1.75)
        # IRDIS y-axis stretches by 0.6 percent after anamorphism correction.
        sys = [90 + radius * np.cos(theta) / 1.006, 90 - radius * np.sin(theta)]
        part = []
        for p, Q, U, I in cycles:
            if p != pa:
                continue
            qu = map_coordinates(Q, sys, order=1) + 1j * map_coordinates(
                U, sys, order=1
            )
            part.append(gaussian_filter(qu * np.exp(-2j * sky), 1.2))
        t = np.stack(part)
        z = np.median(t.real, 0) + 1j * np.median(t.imag, 0)
        blocks.append(z)
    return np.array(blocks, dtype=np.complex64)


def grid(lo=180, hi=520):
    y, x = np.mgrid[-64:65, -64:65] * 12.25
    r = np.hypot(x, y)
    return y, x, (r >= lo) & (r < hi)


def stokes(blocks, lo=180, hi=520):
    y, x, mask = grid(lo, hi)
    sky = np.arctan2(-x, y)
    # Rotate a constant Q,U zero point per block using tangential symmetry.
    # The first estimate uses separate moduli so is insensitive to this step.
    phase = np.angle(blocks[:, mask].sum(1))
    z = np.mean(blocks * np.exp(-1j * phase[:, None, None]), axis=0)
    power = np.mean(abs(blocks), axis=0)

    def axis(a):
        q = (a[mask] * np.exp(2j * sky[mask])).sum()
        return np.angle(q, deg=True) / 2 % 180, abs(q) / np.sum(abs(a[mask]))

    return (
        z,
        np.array([axis(a) for a in (power, z.real, abs(z.imag))]),
        np.array([axis(abs(v)) for v in blocks]),
    )


def project(blocks, angles, rotate=0, harm=2):
    Y, X, m = grid()
    W = np.mean(abs(blocks), axis=0)[m].astype(float)
    W /= W.sum()
    a = np.deg2rad(np.asarray(angles)[:, None] + rotate)
    pro = np.cos(a) * Y[m] - np.sin(a) * X[m]
    return (1 - np.cos(2 * np.pi * harm * pro / (18 * 58.934))) @ W


def stable(blocks, x):
    from scaling import variables, split

    A, F, y, g = variables(x)
    keep = split(x)
    rivals = []
    for r in (0, 90):
        t = project(blocks, x.pa.values, r)
        fit = (t[keep] @ y[keep]) / (t[keep] @ t[keep])
        se = (y - fit * t) ** 2
        err = (
            np.sqrt(np.mean([np.mean(se[g == i]) for i in np.unique(g[~keep])])) * 1000
        )
        rivals.append((fit, err))
    return np.array(rivals)


def view(blocks, d, harm=2):
    from scaling import variables, exponent

    # The VLT supplies direction and relative shape only. Extrapolating
    # H polarized light to optical total light is deliberately approximate.
    C, F, y, g = variables(d)
    beta = exponent(d)[0]
    scale = F ** (beta - 1)
    designs = []
    for rotate in [0, 90]:
        u = project(blocks, d.pa.values, rotate, harm)
        designs.append(np.c_[scale * u])
    designs += [C * scale[:, None]]
    result = []
    for A in designs:
        fit = A @ np.linalg.lstsq(A, y, rcond=None)[0]
        result.append((fit, 1e3 * np.sqrt(np.mean((y - fit) ** 2))))
    return result


if __name__ == "__main__":
    fetch()
    for i in range(2):
        b = blocks_for(aligned(crops(i)))
        print(i, stokes(b)[1:])
