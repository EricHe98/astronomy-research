"""From MAST products to registered contrast maps and sensitivity trials."""

import hashlib
import json
import warnings

import numpy as np

import f200
import stis
import webb
from differential import cross, field, stability, sw, jump_sensitivity, split_profiles
from inject import JS, places, transfer
from obtain import SETS, C, fetch, ids
from positions import H25, trials
from stis import CS, adi, combine, cube, score, stack, weight


def convert(v):
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, np.generic):
        return v.item()
    raise TypeError(type(v))


def summary(m):
    im = stack(m, weight(m))
    d = trials(im, CS, H25)
    d.pop("null")
    return dict(**d, at_full=score(im)[495, 136])


def hubble(out, book):
    data = {}
    for g in SETS:
        fetch(g)
        rec = np.array([combine(v)[1] for v in SETS[g]])
        out["registration_" + g] = rec
        if g == "november":
            continue
        a, theta = cube(g)
        if g == "tentative":
            im = adi(a, theta, data["discovery"])[0]
            book[g] = stis.search(im, np.array([-9600.0, 8525.0]))
            out["weak"] = score(im)[465:526, 107:168]
            continue
        data[g] = (a, theta)
        m = adi(a, theta)
        out[g] = stack(m, weight(m)).astype("f4")
        if g == "cs1":
            continue
        out[g + "_plants"] = stis.recover(a, theta, m)
        out[g + "_rolls"] = m[:, 465:526, 107:168].astype("f4")
        if g == "discovery":
            book["six"] = [stis.search(stack(u, weight(u)), CS) for u in np.split(m, 3)]
            continue
        book["deletions"] = []
        for i in range(len(m)):
            take = np.arange(len(m)) != i
            book["deletions"].append(summary(adi(a[take], theta[take])))
        book["splits"] = [summary(m[j::2]) for j in (0, 1)]
        book["external"] = summary(adi(a, theta, data["discovery"]))
        book["strict"] = summary(adi(*cube("test", True)))


def direct(j):
    # Deliberately simple same-pixel roll difference on the same photons.
    from scipy.ndimage import map_coordinates

    a, p, _ = webb.window(j)
    b = webb.window(j + 1 if j % 2 else j - 1)[0]
    y, x = np.mgrid[-50:51, -115:116]
    f = []
    for d, ref, (cx, cy) in zip(a, b, p, strict=True):
        z = d - ref
        z = stis.blur(z, 1) - stis.blur(z, 4)
        f.append(map_coordinates(z, [cy + y, cx + x], order=1, cval=np.nan))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        v = np.nanmedian(f, axis=0)
    cap = np.nanmedian(abs(v)) * 6
    e = np.sqrt(stis.blur(np.clip(v, -cap, cap) ** 2, 12))
    return (v / e)[50, 115]


def mosaic_shift(a, w, t):
    # Gaia DR3, J2016.0 positions (degrees), mu_alpha*, mu_delta (mas/yr).
    # Used for the preliminary i2d check only. Native data use just the
    # brightest of these stars on the same detector as the forecast.
    refs = np.array(
        [
            [344.43067531429, -29.62273828258, -2.035, -2.576],  # 6606098685560974464
            [344.39760874883, -29.60973557482, 7.255, 0.681],  # 6606101709217400960
            [344.39353937829, -29.59391967406, 3.682, -4.256],  # 6606101777936925696
            [344.42409575560, -29.58869314979, -0.642, -4.748],  # 6606101846656962304
        ]
    )
    pos = refs[:, :2].copy()
    pos += (
        refs[:, 2:]
        * ((t - 51544.5) / 365.25 - 16)
        / np.c_[np.cos(np.deg2rad(pos[:, 1])), np.ones(len(pos))]
        / 3600000
    )
    p = w.all_world2pix(pos, 0)
    out = []
    for x, y in p[np.all((p > 15) & (p < 4300), axis=1)]:
        u, v = np.rint([x, y]).astype(int)
        patch = a[v - 10 : v + 11, u - 10 : u + 11]
        if patch.shape != (21, 21) or not np.isfinite(patch).all():
            continue
        i, j = np.unravel_index(np.argmax(patch), patch.shape)
        yy, xx = np.mgrid[-10:11, -10:11]
        x0, y0 = j - 10, i - 10
        for _ in range(7):
            wt = (patch - np.median(patch)) * np.exp(
                -((yy - y0) ** 2 + (xx - x0) ** 2) / (2 * 1.25**2)
            )
            x0 = (xx * wt).sum() / wt.sum()
            y0 = (yy * wt).sum() / wt.sum()
        out.append([x0 + u - x, y0 + v - y])
    assert len(out) == 3
    return np.median(out, axis=0)


def mosaic_test(j):
    a, w, t, d = webb.plane(webb.mosaic(j))
    # Use the full dither-level coordinates for the science measurement.
    # Reproduce the initial survey of the field around the estimated forecast.
    star = webb.fom(t)
    target = [-9623, 8732] if j == 102 else [-9610, 8619]
    guess = w.all_world2pix([star + target / np.array([0.869, 1]) / 3600000], 0)[0]
    # Exploratory I2D registration from the median of three field-star offsets
    # measured on each mosaic. Relative distortion is not calibrated here.
    off = mosaic_shift(a, w, t)
    x, y = np.rint(guess + off).astype(int)
    s = a[y - 145 : y + 146, x - 145 : x + 146]
    hp = stis.blur(s, 1) - stis.blur(s, 4)
    z = hp / np.sqrt(stis.blur(hp**2, 15))
    return {
        "sha256_science": d,
        "forced": z[145, 145],
        "maximum": np.nanmax(z[135:156, 138:153]),
    }


def nir(out, book):
    book["mosaic"] = {j: mosaic_test(j) for j in (7, 8, 102)}
    book["f200"] = list(f200.checks())
    out["f200_anchor"] = f200.tile(10)[3]
    zall = []
    errors = []
    flux = []
    fake = []
    shifts = []
    injected = []
    drops = []
    test = []
    basic = []
    for j in JS:
        print("NIRCam", j, flush=True)
        z, q, r = field(j, *cross(j))
        sim, amp, _ = transfer(j)
        if j != 102:
            drops.append(stability(j))
            basic.append(direct(j))
            v, e, _, _, _ = sw(j)
            test.append(v[48, 125] / e)
        with np.load(C / f"web-{j}.npz") as f:
            shifts.append(f["shifts"])
        zall.append(z.astype("f2"))
        flux.append(q[175, 185])
        errors.append(r[175, 185])
        # Store independent positions and all their local maps, including failures.
        x, y = np.rint(places() / 30).astype(int).T
        dy, dx = np.mgrid[-3:4, -3:4]
        fake.append(sim[175 + y[:, None, None] + dy, 185 + x[:, None, None] + dx])
        injected.append(amp[175 + y, 185 + x] - q[175 + y, 185 + x])
    book["raw_difference"] = basic
    book["initial_native"] = test
    out.update(
        web=zall,
        flux=flux,
        noise=errors,
        fake=np.array(fake, dtype="f4"),
        shifts=shifts,
        added=injected,
        leave=drops,
        places=places(),
    )


def provenance():
    # Content of every upstream plane or byte range used. Exclude scratch files.
    paths = [
        C / (f + "_sx2.fits")
        for visits in SETS.values()
        for v in visits
        for f in ids(v)
    ]
    for j in JS:
        for k in range(1, 6):
            name = webb.calname(j, k)
            off = webb.calh(name)[2]
            ranges = [(0, 2048)] if j >= 7 else [(0, 380), (1350, 1800)]
            paths.append(C / (name + ".head"))
            paths.extend(
                C / (name + f".{off + 8192 * lo}-{8192 * (hi - lo)}.bin")
                for lo, hi in ranges
            )
    for j in range(1, 11):
        for k in range(1, 6 if j > 8 else 2):
            name = f200.filename(j, k)
            off = webb.calh(name)[2]
            paths.extend([C / (name + ".head"), C / f"{name}.{off}-16777216.bin"])
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def run(dest):
    out, book = {}, {}
    hubble(out, book)
    nir(out, book)
    out["dq"], book["quality"] = webb.quality()
    out["jump"] = jump_sensitivity(out["dq"])
    out.update(split_profiles())
    book["inputs"] = provenance()
    dest.mkdir(exist_ok=True, parents=True)
    np.savez_compressed(dest / "maps.npz", **out)
    (dest / "audit.json").write_text(
        json.dumps(book, default=convert, allow_nan=False, indent=1) + "\n",
        encoding="utf8",
        newline="\n",
    )


if __name__ == "__main__":
    run(C / "replay")
