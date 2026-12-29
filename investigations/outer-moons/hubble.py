"""Measure Varda's reversal relative to field stars in HST program 12237.

The HST data contributed to the relative orbit but not to the fitted solar
orbit. All positions here are topocentric ICRS, with east/north offsets in mas.
"""

import numpy as np
from motion import AU, MAS, ORB, geometry, load, refine, relative
from occultation import Solar, adjust, bins, derivatives, fit_scans, track
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares

VISIT = np.repeat(np.arange(4), [8, 8, 4, 4])
NODES, WT = np.polynomial.legendre.leggauss(13)
WT /= 2
GRID = (1 + NODES) / 2


def predictions(d, *, binned=False, omit_hst=False):
    """Reconstruct the path and its year deletions from Gaia, without any shadow."""
    with np.load("occultation.npz") as f:
        solar = {
            k: f[k] for k in ("times", "obs", "jd", "bodies", "meas", "corrections", "pa", "transit")
        }
    with np.load("comparison.npz") as cc:
        orbit, design, y, keep, t, _ = fit_scans(solar, 174567, cc, quality=1)
    orbit.planets = CubicSpline(
        np.r_[d["dates"], solar["jd"]], np.vstack((d["planets"], solar["bodies"])), extrapolate=False
    )
    data = np.loadtxt("relative.csv", delimiter=",", skiprows=1)
    if omit_hst:
        # Remove all four program 12237 visits used below from the phase adjustment.
        use = np.min(abs(data[:, 1, None] - d["ep"][:, 2]), axis=1) >= 0.2
        assert (~use).sum() == 4
        data = data[use]
    phase = refine(data, 174567)[0]
    _, x = track(load(174567), phase)
    # Frozen smooth nuisance. The main occultation study uses binned slopes instead.
    nuisance = bins(x) if binned else np.c_[x, x**3 / 140**2]
    model = np.c_[design, nuisance]

    def solve(q):
        return np.linalg.lstsq(model[q], y[q], rcond=None)[0][:6]

    group = np.floor((t - 2451545) / 365.25 + 2000)
    alpha = solve(keep)
    others = np.array([solve(keep & (group != k)) for k in np.unique(group)])

    return topocentric(d, orbit, alpha, others, phase)


def topocentric(d, orbit, alpha, others, phase):
    ep = d["ep"]
    # PSTRTIME can precede EXPSTART by tens of seconds. Interpolate Horizons positions.
    mismatch = np.linalg.norm(d["hst"][:, 0, :3] - d["spt"], axis=1)
    print("Largest HST position discrepancy at PSTRTIME, km", max(mismatch))
    assert max(mismatch) < 14
    tv = ep[:, 1, None] + (ep[:, 3] - ep[:, 1])[:, None] * GRID
    spacecraft = np.array(
        [CubicHermiteSpline(time, v[:, :3], v[:, 3:] * 86400)(z) for time, v, z in zip(ep, d["hst"], tv)]
    )
    dt = tv - ep[:, 2, None]
    obs = np.stack([np.ones_like(dt), dt, dt**2], axis=-1) @ d["earth"] + spacecraft / AU
    # Differential deflection at arcsecond distances is negligible here.
    p, J, dist = derivatives(orbit, tv.ravel(), obs.reshape(-1, 3), defl=False)
    center = np.rad2deg(
        np.column_stack([np.arctan2(p[:, 1], p[:, 0]) % (2 * np.pi), np.arcsin(p[:, 2])])
    )
    g = geometry(center) @ J * MAS
    fac = np.c_[np.cos(np.deg2rad(center[:, 1])), np.ones(len(dist))] * 3.6e6
    coord = center + (g @ alpha) / fac
    # Relative phase is tied to UTC. TDB−UTC is 66.184 s here (periodic term <2 ms).
    moon = relative(tv.ravel() - 66.184 / 86400, np.c_[center, dist], ORB[174567], phase)
    year = g @ (others - alpha).T
    pos, vec, alt = [v.reshape(tv.shape + v.shape[1:]) for v in (coord, moon, year)]
    return pos, vec, alt, obs, dist.reshape(tv.shape)


def image_fit(
    d,
    row,
    pred,
    *,
    fraction=None,
    free=False,
    trail=1.0,
    radius=5,
    segment=0,
    common=False,
    systematic=0.02,
    shift=0.0,
    strict=False,
):
    """Fit a source in its own native pixels. Supply neither a mass nor an absolute tie."""
    j, k, *_ = d["crop"][row]
    crval = d["frame"][row, :2]
    jac = d["frame"][row, 2:6].reshape(2, 2)
    loc = d["frame"][row, 6:]
    frac = np.array([np.cos(np.deg2rad(crval[1])), 1]) * 3.6e6
    xy = (pred[0][j] - crval) * frac
    sep = pred[1][j]
    sel = (d["crop"][:row, 0] == j).sum()
    ir = j >= 16
    if not ir:
        flux, noise, q = d[f"u{j}"][sel].astype(float)
        flags = 4 + 16 + 256 + 2048 + 4096
    else:
        reads = d[f"i{j}"][:, sel].astype(float)
        times = d["read_times"][j - 16]
        counts = times[:, None, None] * reads[:, 0]
        flux, q = counts[0], reads[0, 1]
        if segment:
            if segment in (1, 3):
                flux, q = counts[segment], reads[segment, 1]
                z = GRID * times[segment] / times[0]
            else:
                flux = counts[0] - counts[2]
                q = np.bitwise_or(q.astype(int), reads[2, 1].astype(int))
                z = 1 - (1 - GRID) * (times[0] - times[2]) / times[0]
            xy = CubicSpline(GRID, xy)(z)
        noise = np.sqrt(flux.clip(0) + 800)
        # Reject saturated/defective pixels. At a moving field star, an up-the-ramp
        # change is expected. The full exposure uses endpoint counts, not FLT rates.
        # First .853 s check retains zero-read-corrected pixels (DQ 2048).
        flags = (
            1 + 2 + 4 + 8 + 16 + 32 + 128 + 256 + 512 + 1024 + 4096
            if strict or segment == 3
            else 4 + 256 + 512 + 2048
        )
    q = q.astype(int)
    yy, xx = np.mgrid[-5:6, -5:6]
    ok = (noise > 0) & np.isfinite(flux) & ((q & flags) == 0) & (np.maximum(abs(xx), abs(yy)) <= radius)
    yy, xx, data, noise = [v[ok] for v in (yy, xx, flux, noise)]
    # Bilinear interpolation across the empirical library. All optical stamps are on UVIS2.
    grid = d[d["filters"][j]]
    ix, iy = loc / (507 if ir else 682)
    x, y = int(ix), int(iy)
    r = grid[:, x] * (1 - ix + x) + grid[:, x + 1] * (ix - x)
    kernel = (r[y] * (1 - iy + y) + r[y + 1] * (iy - y)) if not common else grid[int(ir), int(ir)]
    ps = spline_filter(kernel * 1e-6)
    inv = np.linalg.inv(jac)
    path = -(xy - WT @ xy) @ inv * trail if k else np.zeros((1, 2))
    weight = WT if k else np.ones(1)
    companion = (WT @ sep) @ inv

    def point(at):
        x, y = (at + path).T[:, :, None]
        return weight @ map_coordinates(
            ps, [32 + 4 * (yy - y), 32 + 4 * (xx - x)], order=3, prefilter=False
        )

    sky = np.median(data)
    total = max(500, (data - sky).clip(0).sum())
    sigma = np.hypot(noise, systematic * (data - sky).clip(0))

    def residual(params):
        z = params[:2]
        f = point(z)
        if not k:
            ratio = params[4] if fraction is None else fraction
            v = params[-2:] if free else companion * (1 + shift)
            f += ratio * point(z + v)
        return (f * params[2] * total + sky + params[3] - data) / sigma

    init = [0.0, 0.0, 0.85, 0.0]
    lo = [-2, -2, 0, -1.0e4]
    hi = [2, 2, 5, 1.0e4]
    if k == 0 and fraction is None:
        init.append(0.2)
        lo.append(0.0)
        hi.append(0.8)
    if k == 0 and free:
        init.extend(companion)
        lo.extend(companion - 1)
        hi.extend(companion + 1)
    fit = least_squares(
        residual, init, bounds=(lo, hi), loss="soft_l1", f_scale=3, x_scale="jac", max_nfev=100
    )
    if not fit.success:
        raise ArithmeticError((j, k, fit.message))
    local = fit.x[:2] @ jac
    quality = np.sqrt(2 * fit.cost / len(data))
    ratio = fit.x[4] if not k and fraction is None else fraction or 0.0
    separation = fit.x[-2:] @ jac if not k and free else WT @ sep
    return crval + local / frac, quality, ratio, separation, ((q & 256) > 0).sum(), fit.cost


def measure(d, pred, **options):
    fits = [image_fit(d, i, pred, **options) for i in range(len(d["crop"]))]
    return tuple(map(np.array, zip(*fits)))


def register(d, pred, fits, plate="shift", release=4, drop=(), segment=0, omit=None):
    """Reference-star offset minus primary offset. A moon pulling Varda gives positive slope."""
    rd, quality, ratio, sep, sat, _ = fits
    p, _, _, obs, _ = pred
    stars = d["dr" + str(release)]
    result = []
    components = []
    for j, time in enumerate(d["ep"][:, 2]):
        use = d["crop"][:, 0] == j
        star = d["crop"][use, 1][1:] - 1
        cat = stars[star]
        ids = np.flatnonzero(use)
        ref = ids[1:]
        target = ids[0]
        # Reject a failed acquisition on image quality, not by agreement with a clock.
        if quality[target] > 4 or VISIT[j] in drop:
            continue
        center = p[j, len(WT) // 2]
        fac = np.array([np.cos(np.deg2rad(center[1])), 1]) * 3.6e6
        direction = geometry(cat[:, :2])
        dt = (time - 2451545) / 365.25 + 2000 - cat[:, 2]
        off = (
            (cat[:, :2] - center) * fac
            + dt[:, None] * cat[:, 3:5]
            - cat[:, 5, None] * (direction @ obs[j, len(WT) // 2])
        )
        primary = WT @ ((p[j] - center) * fac)
        if j >= 16 and segment:
            t = d["read_times"][j - 16]
            z = GRID * t[segment] / t[0] if segment in (1, 3) else 1 - (1 - GRID) * (t[0] - t[2]) / t[0]
            primary = WT @ CubicSpline(GRID, (p[j] - center) * fac)(z)
        offset = (rd[ref] - rd[target]) * fac - off + primary
        usable = (sat[ref] < 4) & (quality[ref] < 4) & (star != omit)
        if not usable.any():
            continue
        u, v = offset[usable].T
        x, y = (off[usable] - primary).T
        z = (x + 1j * y) / 1000
        values = u + 1j * v
        origin = values.mean()
        if plate == "affine" and len(z) >= 3:
            origin = np.linalg.lstsq(np.c_[np.ones(len(z)), z.real, z.imag], values, rcond=None)[0][0]
        elif len(z) > 1 and plate != "shift":
            scale = np.vdot(z - z.mean(), values - values.mean()) / np.sum(abs(z - z.mean()) ** 2)
            origin -= (scale if plate == "similarity" else 1j * scale.imag) * z.mean()
        result.append([j, origin.real, origin.imag, *sep[target], ratio[target]])
        components.extend([[j, star[i], *offset[i]] for i in np.flatnonzero(usable)])
    return np.array(result), np.array(components)


def summary(records):
    j = records[:, 0].astype(int)
    return np.stack([records[VISIT[j] == k, 1:].mean(0) for k in np.unique(VISIT[j])])


def slope(diff, axis):
    """Mass share and orthogonal miss (mas) for a pair of visits."""
    return np.array(
        [diff @ axis / (axis @ axis), diff @ np.array([-axis[1], axis[0]]) / np.linalg.norm(axis)]
    )


def result(v):
    return np.column_stack(
        [slope(v[b, :2] - v[a, :2], v[b, 2:4] - v[a, 2:4]) for a, b in [(1, 2), (0, 1), (2, 3)]]
    )


def stress(d, pred, fits, rows, comp):
    """Challenge the 02→03 comparison. These checks use the same images."""
    v = summary(rows)
    axis = v[2, 2:4] - v[1, 2:4]
    length = np.linalg.norm(axis)
    u = axis / length

    def shift(r):
        a = summary(r)
        return (a[2, :2] - a[1, :2]) @ u

    def alternative(**kw):
        return shift(register(d, pred, fits, **kw)[0])

    base = shift(rows)
    print("Principal recoil and transverse miss, mas", round(base, 3), round(result(v)[1, 0], 3))
    print("Predictions B=0, .0784, .138", np.round(length * np.array([0, 0.0784, 0.138]), 3))
    print("DR3 references", round(alternative(release=3), 3))
    plates = np.array([alternative(plate=plate) for plate in ("rotation", "similarity", "affine")])
    print("Free rotation, similarity, affine where possible", plates.round(3))
    deleted = np.array([alternative(omit=i) for i in range(1, 7)])
    print("Delete UVIS stars 1,2 then IR stars 3 through 6", deleted.round(3))
    star_a = np.stack([comp[comp[:, 1] == i, 2:].mean(0) for i in range(1, 7)])
    print("Individual stellar ties (E,N)", star_a.round(2))
    print("DR4 north position + proper-motion uncertainty at visit, mas (no parallax term)")
    c = d["dr4"][1:7]
    dt = (d["ep"][[8, 8, 16, 16, 16, 16], 2] - 2451545) / 365.25 + 2000 - c[:, 2]
    pm = np.sqrt(c[:, 9] ** 2 + (dt * c[:, 11]) ** 2 + 2 * dt * c[:, 9] * c[:, 11] * c[:, 13])
    print(pm.round(2))
    band = d["filters"][rows[:, 0].astype(int)]
    colors = [
        shift(rows[~np.isin(band, [opt, ir])]) for opt in ("F814W", "F606W") for ir in ("F160W", "F110W")
    ]
    print("F606W then F814W vs F110W and F160W", np.round(colors, 3))
    delta = pred[2].mean(1)
    y = (delta[16:20].mean(0) - delta[8:16].mean(0)).T
    jack = (y @ u).std() * np.sqrt(len(y) - 1)
    print("Solar year-deletion shifts and scale", np.round(y @ u, 3), round(jack, 3))
    mid = len(WT) // 2
    coord, _, _, _, dist = pred
    fac = np.c_[np.cos(np.deg2rad(coord[:, mid, 1])), np.ones(len(coord))] * 3.6e6
    delta = (coord - coord[:, [mid]]) * fac[:, None, :]

    def project(x):
        return (x[16:20].mean(0) - x[8:16].mean(0)) @ u

    # Observer displacement and errors at recorded epochs. Misses neglecting spacecraft motion
    # or using just mid-exposure are first-order estimates for the mean path, not refits.
    observer = (
        (geometry(coord[:, mid]) @ d["hst"][:, 2, :3, None])[:, :, 0] * MAS / (AU * dist[:, mid, None])
    )
    midshift = (delta * WT[None, :, None]).sum(1)
    rate = (delta[:, mid + 1] - delta[:, mid - 1]) / (
        (GRID[mid + 1] - GRID[mid - 1]) * (d["ep"][:, 3] - d["ep"][:, 1])[:, None] * 86400
    )
    timing = sum(abs((rate[j] @ u).mean()) for j in [slice(8, 16), slice(16, 20)])
    east = observer[16:20, 0].mean() - observer[8:16, 0].mean()
    print("Omitting HST shifts east by, mas", round(east, 3))
    print(
        "Geocentric, midpoint-only shifts. Opposite 1 s timing sensitivity, mas",
        np.round([project(observer), -project(midshift), timing], 3),
    )
    for options in ({"binned": True}, {"omit_hst": True}):
        p = predictions(d, **options)
        print(options, round(shift(register(d, p, measure(d, p))[0]), 3))
    j, k = d["crop"][:, :2].T
    pair = (j >= 8) & (j < 20)
    primary = (k == 0) & pair
    optical = primary & (j < 16)
    ir = primary & (j >= 16)
    # Challenge the saturated bright IR star on the opposite side using only the
    # first nonzero read and its own epoch. Retain the full target exposure.
    early = [col.copy() for col in fits]
    for i in np.flatnonzero(k == 8):
        for col, x in zip(early, image_fit(d, i, pred, segment=3)):
            col[i] = x
        p = coord[j[i]]
        t = d["read_times"][j[i] - 16]
        early[0][i] += (WT @ CubicSpline(GRID, p)(GRID * t[3] / t[0])) - WT @ p
    print(
        "Recovered first-read anchor, shift/rotation/similarity/affine",
        np.round(
            [
                shift(register(d, pred, early, plate=plate)[0])
                for plate in ("shift", "rotation", "similarity", "affine")
            ],
            3,
        ),
    )
    early[1][(k != 8) & (k != 0) & (j < 20) & (j >= 16)] = np.inf
    bright = shift(register(d, pred, early)[0])
    print("Only this very red reference (first read), mas", round(bright, 3))

    def trial(**kw):
        # Never let a poorer image model remove data by crossing a quality threshold.
        f = [a.copy() for a in fits]
        todo = pair & (fits[4] < 4) & (fits[1] < 4)
        if not {"segment", "common", "radius", "strict"}.intersection(kw):
            todo &= primary
        for i in np.flatnonzero(todo):
            for a, value in zip(f, image_fit(d, i, pred, **kw)):
                a[i] = value
        f[1] = fits[1]
        rows1, _ = register(d, pred, f, segment=kw.get("segment", 0))
        costs = [(f[5] - fits[5])[m].sum() for m in (optical, ir)]
        print(
            kw,
            "mas",
            round(shift(rows1), 3),
            "Δ profile costs",
            np.round(costs, 2)
            if not ("segment" in kw or "radius" in kw or "strict" in kw)
            else "different pixels",
        )
        if kw.get("free"):
            print("Free fitted separation E,N and flux ratio", np.round(summary(rows1)[1:3, 2:], 3))
        return shift(rows1), f

    for kw in [
        {"free": True},
        {"shift": -0.03},
        {"shift": 0.03},
        {"segment": 1},
        {"segment": 2},
        {"radius": 4},
        {"strict": True},
    ]:
        trial(**kw)
    _, ignored = trial(fraction=0.0)
    # Mix the real optical fit and the ignored infrared source as a worse null.
    combined = [np.where(ir.reshape((-1,) + (1,) * (x.ndim - 1)), y, x) for x, y in zip(fits, ignored)]
    print("Ignoring Ilmare in IR only", round(shift(register(d, pred, combined)[0]), 3))
    for ratio in (0.17, 0.21):
        trial(fraction=ratio)
    common, _ = trial(common=True)
    _, adverse = trial(common=True, fraction=0.17)
    # Only change the IR PSF and light ratio. Retain the observed UVIS profile.
    for col, nominal in zip(adverse, fits):
        col[j < 16] = nominal[j < 16]
    weak = shift(register(d, pred, adverse, omit=2)[0])
    print("IR common kernel + 0.17 + bright optical star alone, mas", round(weak, 3))
    # Stress scale, not an uncertainty with calibrated coverage. For the plates take
    # the larger of the empirical sensitivity and the handbook distortion scale.
    scales = [
        max(2, max(abs(deleted[:2] - base))),
        max(5, max(abs(plates - base)), max(abs(deleted[2:] - base)), abs(bright - base) / 2),
        abs(common - base),
        jack,
        timing,
        max(abs(colors - base)),
    ]
    print(
        "UVIS, IR, PSF, Gaia orbit, 1 s per visit, color",
        np.round(scales, 3),
        "RSS",
        round(np.linalg.norm(scales), 3),
    )
    extreme = np.copy(scales)
    extreme[1] = abs(bright - base)
    print("Full discrepant IR tie instead of half the span", round(np.linalg.norm(extreme), 3))
    # A first moment moves *toward* Ilmare. Its apparent recoil is biased LOW.
    color = v[:, 4] / (1 + v[:, 4])
    photocenter = (color[2] * v[2, 2:4] - color[1] * v[1, 2:4]) @ u
    print("Expected light-center contribution opposite recoil, mas", round(photocenter, 3))
    np.testing.assert_allclose([base, jack, bright, photocenter], [17.505, 0.816, 28.779, 45.117], atol=0.12)
    assert 0 < weak < base
    return base, np.array(scales)


def optical_control(d, pred, fits):
    """Independent optical deblending check around the IR exposure times."""
    frames = d["opt_frame"]
    q = {
        "crop": np.c_[np.arange(4), np.zeros(4, dtype=int)],
        "filters": ["F606W"] * 4,
        "F606W": d["F606W"],
        "frame": frames,
    }
    q.update({f"u{i}": stamp[None] for i, stamp in enumerate(d["opt_data"])})
    # Seed all epochs at due north. This fit allows the moon to move by one pixel in each direction.
    start = (frames[:, None, :2], np.broadcast_to([0.0, 135.0], (4, len(WT), 2)))
    r = measure(q, start, free=True)
    print("F606W Sep 27 fitted E,N (mas), light ratio", np.round(np.c_[r[3], r[2]], 3))
    # The four F606W exposures bracket the IR visit. Linear change over 2.8 hours
    # neglects less than 0.4 mas curvature for this 5.75-day orbit.
    t = d["opt_t"] - 2455467
    j, k = d["crop"][:, :2].T
    use = (k == 0) & (j >= 16) & (j < 20)
    ep = d["ep"][16:20, 2] - 2455467
    assert ep.min() > t.min() and ep.max() < t.max()
    qsep = np.c_[ep, np.ones(4)] @ np.polyfit(t, r[3], 1)
    p2 = [v.copy() for v in pred]
    p2[1][16:20] = qsep[:, None]
    f = [v.copy() for v in fits]
    for n in np.flatnonzero(use):
        for col, x in zip(f, image_fit(d, n, p2, fraction=r[2].mean())):
            col[n] = x
    f[1] = fits[1]
    v = summary(register(d, pred, f)[0])
    print(
        "Optical interpolated sep, Sep27 optical ratio, IR free ratio, B if same color",
        np.round(np.r_[qsep.mean(0), r[2].mean(), fits[2][use].mean(), result(v)[0, 0]], 4),
    )
    np.testing.assert_allclose([r[2].mean(), result(v)[0, 0]], [0.2054, 0.0670], atol=0.0003)
    return q, r, v


"""Optional diagnostic. The F606W stamps show the reversal, not the absolute plate tie."""


def draw_hubble(d, pred, fits, rows, optical, scales, filename="hst-review.png"):
    import matplotlib.pyplot as plt

    q, r, _ = optical
    fig = plt.figure(figsize=(12.5, 4.2), facecolor="white")
    axes = [
        fig.add_axes((0.04, 0.27, 0.2, 0.59)),
        fig.add_axes((0.268, 0.27, 0.2, 0.59)),
        fig.add_axes((0.545, 0.27, 0.42, 0.59)),
    ]
    dark = "#13283c"
    teal = "#087473"
    row = np.flatnonzero((d["crop"][:, 0] == 8) & (d["crop"][:, 1] == 0))[0]
    for ax, date, stamp, frame, rd, sep in [
        (axes[0], "1 September 2010", d["u8"][0, 0], d["frame"][row], fits[0][row], fits[3][row]),
        (axes[1], "27 September 2010", q["u1"][0, 0], q["frame"][1], r[0][1], r[3][1]),
    ]:
        yy, xx = np.mgrid[-5.5:6.5, -5.5:6.5]
        pts = np.stack([xx, yy], -1) @ frame[2:6].reshape(2, 2)
        pts -= (rd - frame[:2]) * [np.cos(np.deg2rad(frame[1])) * 3.6e6, 3.6e6]
        ax.set_facecolor("#203042")
        ax.pcolormesh(
            pts[:, :, 0],
            pts[:, :, 1],
            np.arcsinh(stamp / 150),
            vmin=0,
            vmax=np.arcsinh(5500 / 150),
            cmap="magma",
            rasterized=True,
        )
        ax.set(xlim=(199, -199), ylim=(-199, 199), xticks=[], yticks=[], aspect="equal")
        ax.set_title(date, loc="left", color=dark, fontsize=12, fontweight="bold", pad=10)
        ax.scatter(*sep, s=610, facecolor="none", edgecolor="#56f4fa", linewidth=1.45)
        ax.plot([172, 72], [-168, -168], lw=2, color="white")
        ax.text(123, -155, "100 mas", ha="center", va="bottom", color="white", fontsize=8)
        for side in ax.spines.values():
            side.set_visible(False)
    ax = axes[2]
    ax.set_title(
        "How far did Varda move the other way?",
        loc="left",
        fontsize=12,
        color=dark,
        fontweight="bold",
        pad=10,
    )
    v = summary(rows)
    axis = v[2, 2:4] - v[1, 2:4]
    y = (v[2, :2] - v[1, :2]) @ axis / np.linalg.norm(axis)
    ax.set(xlim=(-4, 46), ylim=(-0.1, 1), yticks=[], xticks=[0, 10, 20, 30, 40])
    ax.set_xlabel("Projected recoil (milliarcseconds)", fontsize=10, color=dark)
    for p, label, col in [
        (0, "No pull", dark),
        (0.0784, "7.8% of mass", teal),
        (0.138, "13.8% of mass", "#993d26"),
    ]:
        x = p * np.linalg.norm(axis)
        ax.axvline(x, linestyle="--", ymax=0.827, color=col, lw=1.6, zorder=0)
        ax.text(x, 0.88, label, color=col, fontsize=10, ha="center", va="center", fontweight="bold")
    for m, w in ((np.linalg.norm([*scales, 3**0.5 * scales[1]]), 1.45), (np.linalg.norm(scales), 6)):
        ax.plot([y - m, y + m], [0.42, 0.42], color=dark, lw=w, solid_capstyle="round")
    ax.scatter(y, 0.42, s=90, color="white", edgecolor=dark, lw=2, zorder=3)
    ax.text(
        y,
        0.6,
        f"Hubble  {y:.1f} mas",
        va="center",
        ha="center",
        fontsize=11,
        backgroundcolor="white",
        color=dark,
        fontweight="bold",
    )
    ax.text(
        21,
        0.14,
        "Calibration checks span ±7.9 to ±12.5 mas",
        ha="center",
        fontsize=9.5,
        color=dark,
        backgroundcolor="white",
    )
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.tick_params(labelsize=9)
    fig.text(
        0.04, 0.17, "Ilmarë (circle) switches sides. North is up, east is left.", fontsize=10, color=dark
    )
    fig.text(
        0.04,
        0.053,
        "The pictures show the moon in visible light. The recoil measurement uses nearby stars and infrared images on 27 September.",
        fontsize=10,
        color=dark,
    )
    fig.savefig(filename, dpi=155)
    plt.close(fig)


def remeasure(d, state, data, phase, subset):
    q = data["catalog"] == subset if subset else np.ones(len(data["night"]), bool)
    t = data["time"][q]
    obs = data["station"][q]
    rd = data["rd"][q]
    mjd = data["night"][q]
    years = data["year"][q]
    o = Solar(state)
    # Independent rectilinear initialization and six-parameter nonlinear fit per subset.
    resid, design, _ = adjust(o, rd, t, obs)
    dates, indices = np.unique(mjd, return_index=True)

    def median(x):
        return np.stack([np.median(x[mjd == day], axis=0) for day in dates])

    X, y = median(design), median(resid)

    def solve(use):
        D = X[use].reshape(-1, 6)
        z = y[use].ravel()
        res = least_squares(
            lambda w: D @ w + z,
            np.zeros(6),
            jac=lambda w: D.copy(),
            loss="soft_l1",
            f_scale=80,
            x_scale="jac",
        )
        assert res.success
        return res.x

    dx = solve(np.ones(len(y), bool))
    dy = np.array([solve(years[indices] != yr) - dx for yr in np.unique(years)])
    o.x0 += o.scale * dx
    pred = topocentric(d, o, np.zeros(6), dy, phase)
    fits = measure(d, pred)
    rows, parts = register(d, pred, fits)
    visits = summary(rows)
    axis = np.diff(visits[:3, 2:4], axis=0)
    n = np.linalg.norm(axis, axis=1)
    u = axis / n[:, None]

    def project(points):
        delta = np.diff(points[:3, :2], axis=0)
        return np.sum(delta * u, axis=1)

    nominal = project(visits)
    yearsky = pred[2]
    means = np.stack(
        [
            (group * WT[None, :, None, None]).sum(1).mean(0)
            for group in np.split(yearsky, [8, 16, 20])[:3]
        ]
    )
    projected = np.einsum("kp,kpn->kn", u, np.diff(means, axis=0))
    jack = projected.std(axis=1) * np.sqrt(len(dy) - 1)
    print(
        subset or "all",
        len(t),
        "exposures",
        len(dates),
        "UTC dates, residual RMS (E,N)",
        np.sqrt(np.mean((y + X @ dx) ** 2, axis=0)).round(1),
    )
    print(
        "31 Aug to 1 Sep, 1 to 27 Sep. Recoil, share, transverse miss and orbit-only jackknife",
        np.round(
            np.c_[
                nominal,
                nominal / n,
                np.sum(np.diff(visits[:3, :2], axis=0) * np.c_[-u[:, 1], u[:, 0]], axis=1),
                jack,
            ],
            4,
        ),
    )
    if not subset:
        for kw in (
            {"omit": 1},
            {"omit": 2},
            {"release": 3},
            {"plate": "rotation"},
            {"plate": "similarity"},
        ):
            print(kw, project(summary(register(d, pred, fits, **kw)[0])).round(3))
        use = d["filters"][rows[:, 0].astype(int)] == "F606W"
        same = summary(rows[use])
        print("F606W only on first two dates", round((same[1, :2] - same[0, :2]) @ u[0], 3))
        # The two second-visit anchors constrain one shared roll and plate scale.
        # The first visit alone has no redundant anchor.
        z = []
        off = []
        for k in range(3):
            anchor = d["crop"][:, 1] == k + 1
            ref = fits[0][anchor]
            body = fits[0][d["crop"][:, 1] == 0][d["crop"][anchor, 0]]
            xy = (ref - body).mean(0) * [np.cos(np.deg2rad(body[:, 1].mean())), 1] * 3.6e6
            z.append(complex(*xy))
            off.append(complex(*parts[parts[:, 1] == k, 2:].mean(0)))
        scale = (off[2] - off[1]) / (z[2] - z[1])
        dz = np.mean(z[1:]) - z[0]
        observed = np.mean(off[1:]) - off[0]
        null = observed / dz
        corrected = observed - dz * np.array([1j * scale.imag, scale])
        print(
            "Shared UVIS roll and similarity, projected mas",
            np.round(corrected.real * u[0, 0] + corrected.imag * u[0, 1], 3),
        )
        print(
            "Shared transform forced to zero recoil misses star pair by, mas",
            round(abs((null - scale) * (z[2] - z[1])), 2),
        )
        print(
            "Intra-visit changes for a 0.0784 share, mas",
            np.round(
                [
                    np.linalg.norm(np.diff(pred[1][[lo, hi], len(WT) // 2], axis=0)) * 0.0784
                    for lo, hi in [(0, 7), (8, 15), (16, 19)]
                ],
                3,
            ),
        )
        print("Lengths of the two predicted axes", n.round(3))
    return nominal, jack


def ground(d):
    """Only the ground positions determine this trajectory. HST anchors still use Gaia."""
    data = {k.removeprefix("ps1_"): v for k, v in d.items() if k.startswith("ps1_")}
    with np.load("occultation.npz") as f:
        # Read only DE440s Sun and planet positions. No target positions.
        state = {
            "jd": np.r_[data["jd"], d["dates"], f["jd"]],
            "bodies": np.vstack([data["planets"], d["planets"], f["bodies"]]),
        }
    phase = refine(np.loadtxt("relative.csv", delimiter=",", skiprows=1), 174567)[0]
    assert len(data["rd"]) == 164 and len(np.unique(data["night"])) == 57
    results = np.array([remeasure(d, state, data, phase, name) for name in ("", "Gaia2", "2MASS")])
    np.testing.assert_allclose(
        results[:, 0], [[13.58, 18.01], [13.57, 18.22], [13.64, 16.76]], rtol=0, atol=0.08
    )
    np.testing.assert_allclose(
        results[:, 1], [[0.04, 0.85], [0.04, 0.86], [0.07, 1.58]], rtol=0, atol=0.08
    )
    return results


def check(packet="hubble.npz", audit=False, figure=False):
    with np.load(packet) as f:
        d = dict(f)
    pred = predictions(d)
    fits = measure(d, pred)
    rows, comp = register(d, pred, fits)
    v = summary(rows)
    print("Visits, inferred center minus Varda, moon vector (mas E, N), light ratio", np.round(v, 4))
    print("Moon share, transverse miss. Columns 02→03, 01→02, 03→04", np.round(result(v), 4))
    np.testing.assert_array_equal(rows[:, 0], np.arange(23))
    np.testing.assert_allclose(result(v)[0], [0.0639, 0.0792, 0.0658], atol=0.0003)
    np.testing.assert_allclose(result(v)[1], [4.06, -2.14, 9.58], atol=0.08)
    opt = optical_control(d, pred, fits)
    if audit or figure:
        _, scales = stress(d, pred, fits, rows, comp)
        ground(d)
        if figure:
            draw_hubble(d, pred, fits, rows, opt, scales)
    return d, pred, fits, rows, comp


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--audit", action="store_true", help="Re-fit alternative templates, anchors and controls"
    )
    cli.add_argument(
        "--figure", action="store_true", help="Draw the optical reversal and the calibration test"
    )
    cli.add_argument(
        "--ground-only",
        action="store_true",
        help="Rebuild the short path without solar-system scans from Gaia",
    )
    args = cli.parse_args()
    if args.ground_only:
        with np.load("hubble.npz") as f:
            ground(dict(f))
    else:
        check(audit=args.audit, figure=args.figure)
