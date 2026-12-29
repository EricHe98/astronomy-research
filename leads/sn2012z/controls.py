"""Green-band controls and blind flux insertions using other stars, not model PSFs."""

import sys

import numpy as np
import pandas as pd

from aperture import centers
from register import C, aligned
from scene import STARS, load, profiles, scale, solve


def donors(f):
    # Rank by early reference brightness only. Use observed sub-pixel sampling.
    xy = f.here(np.load(C / "stars.npy")[:22])
    x, y, d, ok = f.agg(xy, 6)
    p = np.stack((x, y), axis=-1) - xy[:, None, :]
    r = np.linalg.norm(p, axis=2)
    use = ok & (r >= 4) & (r < 6)
    result = []
    # ACS ISR 2020-08 Table 3. Normalize the 3-pixel donor to the same
    # 10-pixel reference as each band's library point-spread function.
    ee = {"F435W": 0.793 / 0.907, "F555W": 0.796 / 0.914, "F814W": 0.770 / 0.914}[
        f.v["band"].split("-")[-1]
    ]
    for i in range(len(xy)):
        if use[i].sum() < 20 or not ok[i, r[i] < 1.7].all():
            continue
        bg = np.median(d[i, use[i]])
        a = d[i] - bg
        core = (r[i] < 3) & ok[i]
        # Donor can be blended. Screen for cosmic rays and offset neighbours.
        s = a[core].sum()
        if s < 155 * scale(f) or s > 1600 * scale(f) or a[core].max() > 0.34 * s:
            continue
        if np.linalg.norm(a[core] @ p[i, core] / s) > 0.32:
            continue
        z = np.where(core, a / s * ee, 0).reshape(13, 13)
        result.append((xy[i] % 1, z))
    return result


def inject(star, point, templates):
    # Whole-pixel translation preserves the actual PSF and subpixel mismatch.
    frac = star % 1

    def dist(t):
        return np.linalg.norm((t[0] - frac + 0.5) % 1 - 0.5)

    d, z = min(templates, key=dist)
    ij = (
        np.rint(point - star + frac).astype(int)
        - np.rint(frac - d).astype(int)
        - np.rint(d).astype(int)
        + 6
    )
    return z[ij[:, 1].clip(0, 12), ij[:, 0].clip(0, 12)]


def at_site(f, data):
    """Keep the exact empirical injection on the registered zero-DQ pixels."""
    from scene import ANCHOR

    if not f.v["band"].startswith(("2005-", "2006-", "2019-", "2025-")):
        return np.zeros(len(data))
    center = f.here(ANCHOR[None, :])[0]
    return inject(center, center + data[:, :2], donors(f)) * scale(f)


def measure(g, cen):
    trials = []
    # Sky offsets and stars. Force the same blend geometry around each test site.
    for r in g.f:
        f = aligned(r)
        p = f.here(cen)
        x, y, d, ok = f.agg(p, 12)
        j = f.jac + f.trans[1:]
        inv = np.linalg.inv(j)
        tmpl = donors(f) if f.v["band"].endswith("F555W") and r.startswith("j") else []
        group = []
        for i, t in enumerate(p):
            xy = np.column_stack((x[i, ok[i]], y[i, ok[i]]))
            uv = (xy - t) @ inv
            if np.sum(np.linalg.norm(uv, axis=1) < 3) < 6:
                group.append(None)
                continue
            a = profiles(f.kernel, xy - t, STARS[:11] @ j) * scale(f)
            item = (uv, a, d[i, ok[i]])
            alt = None
            if tmpl:
                alt = inject(t, xy, tmpl) * scale(f)
            group.append((item, alt))
        trials.append(group)
    rng = np.random.default_rng(201202)
    amounts = rng.permutation(np.resize([15.0, 24.0, 34.0], len(cen)))
    rows = []
    for i in range(len(cen)):
        data = [t[i] for t in trials if t[i] is not None]
        if len(data) < 2:
            continue
        orig = [q for q, _ in data]
        f, e, _, _ = solve(orig, 10.0, 11)
        clean = [q for q, ins in data if ins is not None]
        row = [g.band.iloc[0], i, len(data), f[0], e[0], len(clean)]
        if len(clean) < 2:
            rows.append(row + [None, None])
            continue
        changed = [
            (p, a, d + amounts[i] * ins) for (p, a, d), ins in data if ins is not None
        ]
        b = solve(clean, 10.0, 11)[0] if len(clean) < len(orig) else f
        a = solve(changed, 10.0, 11)[0]
        rows.append(row + [amounts[i], a[0] - b[0]])
    return pd.DataFrame(
        rows, columns=["band", "id", "n", "flux", "err", "nadd", "input", "change"]
    )


def run(late):
    frames = load()[0]
    cen, _ = centers()
    rows = []
    for label, g in frames.groupby("band"):
        if label[:4] not in ("2005", "2016", "2019", "2020", "2025") or (
            not late and label.startswith("2025")
        ):
            continue
        dest = C / (label + "-donors.csv")
        if not dest.exists():
            measure(g, cen).to_csv(dest, index=False)
        d = pd.read_csv(dest)
        if d.input.notna().any():
            print(
                label,
                len(d),
                np.nanpercentile(d.change / d.input, [10, 50, 90]),
                d.iloc[0].to_list(),
            )
        rows.append(d)
    aperture = pd.read_csv(C / "apertures.csv")
    fields = aperture.merge(
        pd.concat(rows), on=["band", "id"], how="outer", validate="1:1"
    )
    keys = aperture.drop_duplicates("id").set_index("id")
    for name in ("x", "y", "kind"):
        fields[name] = fields[name].fillna(fields.id.map(keys[name]))
    fields.to_csv(
        "field.csv.gz",
        index=False,
        float_format="%.8g",
        compression={"method": "gzip", "mtime": 0},
    )


if __name__ == "__main__":
    run("--late" in sys.argv)
