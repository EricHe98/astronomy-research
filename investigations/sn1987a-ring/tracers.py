"""Retrospective line-identity tests on the southwest arc, independent of archive code offline."""

from hashlib import sha256

import numpy as np

C = 299792.458
SYS = 286.7
WAVE = dict(
    iron=1.2570,
    blend=1.6440,
    mir=5.3401693,
    argon=6.9853,
    hydrogen=1.2570 * 1.87561 / 1.28216,
    silicon=1.6073,
)
# The hydrogen coordinate is where Pa alpha would fall if the 1.257 feature were Pa beta.
BANDS = [(600, 1100, 3650, 4200), (750, 1200, 3800, 4500), (-5000, -4050, 4050, 5000)]


def extract():
    """Reopen registered JWST products at new wavelengths. Cache only explicit byte ranges."""
    from math import prod

    from astropy.io import fits

    from arc import aperture
    from spectra import C as cache, NAMES, get, header

    def block(lo, hi):
        p = cache / f"{name}.{lo}_{hi}.bin"
        if not p.exists():
            p.write_bytes(get(name, lo, hi - 1))
        raw = p.read_bytes()
        assert len(raw) == hi - lo
        return raw

    def pad(size):
        return 2880 * ((size + 2879) // 2880)

    def quality(pos, size):
        # Walk the image extensions, including ERR, to find corresponding data quality.
        for _ in range(5):
            cards = block(pos, pos + 5760)
            end = next(i + 80 for i in range(0, len(cards), 80) if cards[i : i + 8] == b"END     ")
            hd = fits.Header.fromstring(cards[:end].decode("ascii"), sep="")
            pos += pad(end)
            shape = tuple(hd[f"NAXIS{j}"] for j in range(1, hd["NAXIS"] + 1))
            if hd["EXTNAME"] == "DQ":
                assert shape == (nx, ny, size) and hd["BITPIX"] == 32 and hd.get("BSCALE", 1) == 1
                return pos, hd.get("BZERO", 0)
            pos += pad(prod(shape) * abs(hd["BITPIX"]) // 8)
        raise ValueError("Missing DQ extension")

    ref = np.load("lines.npz")
    out = {}
    for i, base in enumerate(NAMES):
        for product, keys in (
            [(base, ["mir"]), (base.replace("short", "long"), ["argon"])]
            if "miri" in base
            else [(base, ["iron", "blend", "hydrogen", "silicon"])]
        ):
            name = product + "_s3d.fits"
            wcs, xy, off, ny, nx, wave = header(product)
            head = (cache / (name + ".head")).read_bytes()
            assert fits.getheader(cache / (name + ".head"))["CRDS_CTX"] == "jwst_1584.pmap"
            mat = wcs.pixel_scale_matrix * 3600
            mat[0] *= -1
            np.testing.assert_allclose(mat, ref[f"{i}_m"], atol=1.0e-6)
            d = ref[f"{i}_offset"]
            if "long" not in product:
                np.testing.assert_allclose(xy, ref[f"{i}_xy"], atol=1.0e-5)

            def weight(delta=(0, 0), step=16):
                return [
                    aperture(mat, xy, (ny, nx), d + delta, lo, hi, step)
                    for lo, hi in [(0.68, 1.08), (0, 1.30)]
                ]

            arc, allsky = weight()
            rows = [*arc, allsky.sum(0)]
            for radius in (0.05, 0.1):
                for t in np.arange(8) * np.pi / 4:
                    small, full = weight(radius * np.array([np.cos(t), np.sin(t)]), 8)
                    rows.extend([small[6], full.sum(0)])
            weights = np.array(rows)
            step = 4 * ny * nx
            ptr, zero = quality(off + pad(step * len(wave)), len(wave))
            for key in keys:
                u = C * (wave / WAVE[key] - 1) - SYS
                first, last = np.searchsorted(u, [-5050, 5050])
                assert 0 < first < last < len(wave)
                v = u[first:last]
                q = [block(start + first * step, start + last * step) for start in (off, ptr)]
                z = np.frombuffer(q[0], ">f4").reshape(len(v), -1).astype(float)
                dq = np.frombuffer(q[1], ">i4").reshape(z.shape).astype("i8") + zero
                assert np.isfinite(z[:, weights.any(0)]).all()
                flagged = (dq[:, weights.any(0)] != 0).sum()
                print(name, key, "flagged pixels", flagged, flush=True)
                assert flagged == 0
                f = (np.nan_to_num(z) @ weights.T).astype("f4")
                k = f"{key}{i}_"
                out[k + "flux"] = f
                out[k + "v"] = v
                out[k + "factor"] = (
                    1.0e8
                    * np.diff(v).mean()
                    / WAVE[key]
                    / (1 + (v + SYS) / C) ** 2
                    * abs(np.linalg.det(mat))
                    / 206264.806**2
                )
                out[k + "bytes"] = np.array(
                    [[s + first * step, s + last * step - 1] for s in (off, ptr)]
                )
                out[k + "sha256"] = np.array([sha256(b).hexdigest() for b in [head, *q]])
                out[k + "product"] = name
    return out


def rebuild():
    from pathlib import Path

    out = extract()
    if Path("tracers.npz").exists():
        with np.load("tracers.npz") as old:
            assert set(out) == set(old.files)
            for key, array in out.items():
                if key.endswith(("_flux", "_factor", "_v")):
                    np.testing.assert_allclose(array, old[key], rtol=3.0e-6, atol=2.0e-6)
                else:
                    np.testing.assert_array_equal(array, old[key])
        print("All header and science hashes, byte intervals and tracer spectra reproduced.")
    else:
        np.savez_compressed("tracers.npz", **out)


def spectra(data, line, i, variant=None, blue=False):
    k = f"{line}{i}_"
    v = data[k + "v"] * (-1 if blue else 1)
    x = data[k + "flux"].astype(float)
    low, high, lo, hi = BANDS[
        variant if variant is not None else (0 if line in ("iron", "hydrogen") else 2)
    ]
    a = (v >= low) & (v < high)
    b = (v >= lo) & (v < hi)
    q, p = np.median(x[a], axis=0), np.median(x[b], axis=0)
    back = q + (p - q) * (v[:, None] - v[a].mean()) / (v[b].mean() - v[a].mean())
    return v, (x - back) * data[k + "factor"][:, None]


def bounds(u):
    return (u >= 1200) & (u < 3500)


def silicon(u):
    # Same gas velocity, alternate transition. Expressed on the iron velocity axis.
    return (u + C + SYS) * 1.6440 / 1.6459 - C - SYS


def compare(data, line, i, j, variant=None, blue=False):
    v, a = spectra(data, line, i, variant, blue)
    u, b = spectra(data, line, j, variant, blue)
    np.testing.assert_allclose(v, u)
    ok = bounds(v) if line != "silicon" else ((v >= silicon(1200)) & (v < silicon(3500)))
    return a[ok].sum(0), b[ok].sum(0)


def project(template, observed):
    amp = np.maximum(0, (template * observed).sum(-1) / (template * template).sum(-1))
    model = amp[..., None] * template
    return model, np.linalg.norm(observed - model, axis=-1) / np.linalg.norm(observed, axis=-1)


def profiles(data, i, variant=0, stress=False, dv=0):
    """Predict growth with the other branch of Fe+, or silicon with the same speeds."""
    inds = [6, *range(9, 41, 2)] if stress else [6]
    u = data[f"blend{i}_v"]
    x = u[bounds(u)]

    def sample(line, epoch, grid):
        v, f = spectra(data, line, epoch, variant if line == "iron" else 2)
        density = f * 100 / np.diff(v).mean()
        return np.stack([np.interp(grid, v, density[:, index]) for index in inds])

    def delta(line, grid):
        a, b = [sample(line, k, grid) for k in (i, i + 4)]
        if not stress:
            return b[0] - a[0]
        # Separate displacements between visits, shared between lines.
        factors = np.array([0.9 / 1.1, 1.0, 1.1 / 0.9])
        return b[None, :, None, :] - a[:, None, None, :] * factors[None, None, :, None]

    target = delta("blend", x)
    if stress:
        target = target[:, :, None, :, :]
    result = []
    for grid in (x + dv, silicon(x + dv)):
        template = delta("iron", grid)
        result.append(project(template[:, :, :, None, :] if stress else template, target))
    return x, target, *result


def report(data, full):
    bases = [6, *range(9, 41, 2)]
    ellipse = [8, *range(10, 41, 2)]
    measured = []
    shape = []
    for i, j in [(0, 4), (1, 5), (2, 6), (3, 6)]:
        for line in ["iron", "blend", "hydrogen", "silicon"] if i < 2 else ["mir", "argon"]:
            a, b = compare(data, line, i, j)
            c, d = compare(data, line, i, j, blue=True)
            control = abs(np.r_[np.delete((b - a)[:8], 6), (d - c)[:8]]).max()
            adverse = 0.9 * b[bases].min() - 1.1 * a[bases].max()
            print(
                i,
                line,
                "early late change max_control min_change",
                np.round([a[6], b[6], b[6] - a[6], control, adverse], 4),
            )
            if line in ("iron", "argon"):
                assert adverse > control
                print("arc and full gains", b[6] / a[6], b[8] / a[8])
                measured.append([a[6], b[6], control, adverse])
            if line in ("hydrogen", "silicon"):
                assert abs(b[6] - a[6]) < control
            if i in (0, 2) and line not in ("hydrogen", "silicon"):
                # Did the entire ellipse get preferentially brighter at its fastest velocities?
                v, y = spectra(data, line, i)
                _, q = spectra(data, line, j)
                lo, hi = (v >= 1200) & (v < 2200), (v >= 2200) & (v < 3500)
                change = (q[hi, 8].sum() / q[lo, 8].sum()) / (y[hi, 8].sum() / y[lo, 8].sum())
                print("high / low ratio change", change)
                shape.append(change)
        if i < 2:
            x, y, (fe, rf), (si, rs) = profiles(data, i)
            first, last = compare(data, "iron", i, j)
            blend, end = compare(data, "blend", i, j)
            print(
                "residual fractions Fe, Si",
                rf,
                rs,
                "early ratio predicts",
                blend[6] * last[6] / first[6],
                "observed",
                end[6],
            )
            np.testing.assert_allclose(
                [rf, rs, blend[6] * last[6] / first[6], end[6]],
                [[0.05364, 0.52554, 39.383, 38.542], [0.05033, 0.63031, 39.018, 39.030]][i],
                atol=0.001,
            )
            if full:
                for bg in range(3):
                    a, b = compare(data, "iron", i, j, bg)
                    _, _, (_, f), (_, s) = profiles(data, i, bg, True)
                    assert np.all(f < s) and s.size == 2601
                    print(
                        "variant, minimum change, maximum Fe residual, minimum Si residual, ties/reversals, tests",
                        bg,
                        round(0.9 * b[bases].min() - 1.1 * a[bases].max(), 3),
                        round(f.max(), 4),
                        round(s.min(), 4),
                        np.count_nonzero(f >= s),
                        f.size,
                    )
                print(
                    "velocity offset stress",
                    [
                        (q, *(round(float(p[1]), 3) for p in profiles(data, i, dv=q)[2:]))
                        for q in (-100, 100)
                    ],
                )
    np.testing.assert_allclose(
        measured,
        [
            [14.976, 42.958, 3.104, 13.007],
            [23.491, 42.714, 1.359, 2.539],
            [6.174, 16.251, 1.524, 3.687],
            [8.468, 16.251, 1.237, 1.455],
        ],
        atol=0.002,
    )
    np.testing.assert_allclose(shape, [0.705, 1.428, 1.208, 1.58], atol=0.002)
    # A uniform absorbing screen requires the log gains to scale as wavelength**(-p).
    a, b = compare(data, "mir", 2, 6)
    lower = 0.9 * b[ellipse].min() / (1.1 * a[ellipse].max())
    upper = max(
        (1.1 * d[ellipse].max() / (0.9 * c[ellipse].min()))
        for c, d in (compare(data, "iron", 0, 4, v) for v in range(3))
    )
    np.testing.assert_allclose([upper, lower], [2.7375, 1.6366], atol=0.0002)
    print(
        "Whole ellipse, 1.257 upper, 5.340 lower, p upper",
        upper,
        lower,
        np.log(np.log(upper) / np.log(lower)) / np.log(WAVE["mir"] / WAVE["iron"]),
    )


if __name__ == "__main__":
    rebuild()
