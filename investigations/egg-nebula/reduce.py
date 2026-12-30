"""Build reduced ring profiles and calibration ledgers, using only cached archive products."""

from measure import *
from register import C, FAMILIES, refs
import hashlib, warnings
from astropy.io import fits


def pack(z):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        m = [np.nanmedian(a, axis=1) for a in (z, z[:, ::2], z[:, 1::2])]
    cover = np.array(
        [np.isfinite(z[:, :, (R >= a) & (R < b)]).mean(axis=(1, 2)) for a, b in BANDS]
    )
    return np.stack(m), cover


def stamps(im, ctr):
    # A display product, separate from the measurements. Log stretch plus
    # a local contrast term, suppressed wherever the weight is incomplete.
    y, x = np.mgrid[-280:281, -280:281] * 0.08
    valid = np.isfinite(im)
    v = np.log(np.maximum(0.03, np.nan_to_num(im)) + 0.01)

    def smooth(s):
        return gaussian_filter(v * valid, s) / np.maximum(
            1e-6, gaussian_filter(valid.astype("f"), s)
        )

    a = smooth(1.5)
    view = (a - smooth(10)) * 1.08 + np.clip((a + 3.15) / 7, 0, 0.48)
    pos = np.array([630 + (y + ctr[1]) / 0.04, 630 + (-x + ctr[0]) / 0.04])
    display = map_coordinates(view, pos, order=1)
    mask = map_coordinates(valid.astype("f"), pos, order=1)
    return np.where(mask > 0.998, np.clip(58 + 320 * display, 1, 255), 0).astype("u1")


def small(keys):
    """Small-field HRC and UVIS comparisons. No outer affine reference stars."""
    from astropy.wcs import WCS
    from register import world
    from scipy.signal import correlate

    views = []
    for key in keys:
        with fits.open(C / (key + "_drz.fits")) as h:
            w = WCS(h["SCI"].header)
            data = h["SCI"].data
            weight = h["WHT"].data
            y, x = np.mgrid[-630:631, -630:631] * 0.04
            pix = w.all_world2pix(world(np.c_[x.ravel(), y.ravel()]), 0).T[::-1]
            z = map_coordinates(np.nan_to_num(data), pix, order=3).reshape(x.shape)
            ok = (
                map_coordinates((weight > 0).astype(float), pix, order=1).reshape(
                    x.shape
                )
                > 0.999
            )
            views.append(np.where(ok, z, np.nan))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        z = np.nanmedian(views, axis=0)
    ok = np.isfinite(z)
    ref, c = prep("02")

    def filt(im):
        v = np.log(0.05 + np.maximum(0, np.nan_to_num(im)))
        return gaussian_filter(v, 1.5) - gaussian_filter(v, 5)

    a, b = filt(ref), filt(z)
    shifts = []
    for xx, yy in [(-1, 1), (-3, -8.3)]:
        i, j = round(630 + yy / 0.04), round(630 + xx / 0.04)
        patch = a[i - 36 : i + 37, j - 36 : j + 37]
        q = b[i - 80 : i + 81, j - 80 : j + 81]
        corr = lambda u, v: correlate(u, v, mode="valid", method="fft")
        n = patch.size
        ones = np.ones_like(patch)
        mat = corr(q, patch - patch.mean()) / (
            patch.std() * np.sqrt(n * corr(q * q, ones) - corr(q, ones) ** 2)
        )
        dy, dx = np.unravel_index(np.argmax(mat), mat.shape)
        shifts.append([(dx - 44) * 0.04, (dy - 44) * 0.04, mat.max()])
    middle = ORIGIN + np.mean(shifts, axis=0)[:2]
    z[~ok] = np.nan
    aux = {}
    for j, delta in enumerate([np.zeros(2), *(0.04 * np.eye(2)), *(-0.04 * np.eye(2))]):
        p = profile(z, middle + delta)
        aux["m09_" + str(j)], aux["c09_" + str(j)] = pack(p)
    aux["tie09"] = np.asarray(shifts)
    return aux


def bridge(out):
    from calibration import table

    early = small(FAMILIES["hr"])
    aux = small(["ib1m01021"])
    short = small(["ib1m01011"])
    for k, x in [("hr", early), ("09", aux), ("short", short)]:
        out["tie" + k] = x["tie09"]
        out["m" + k] = x["m09_0"]
        out["c" + k] = x["c09_0"]
    variants = []
    for j in range(5):
        tmp = []
        for a, b in [
            ("02", "09"),
            ("09", "16"),
            ("09", "24"),
            ("hr", "09"),
            ("hr", "short"),
        ]:
            ne = {
                s + k: x[s + "09_" + str(j)]
                for k, x in [("09", aux), ("short", short)]
                for s in ("c", "m")
            }
            with np.errstate(divide="ignore", invalid="ignore"):
                p = opposed(table({**out, **ne}, a, b))
            tmp.append(
                [
                    [len(x), x.speed.median()]
                    for lo in [6, 8]
                    for x in [p[p.valid & (p.low == lo)]]
                ]
            )
        variants.append(tmp)
    out["bridge"] = np.array(variants)


def build():
    out = {}
    modes = {
        "nominal": {},
        "dilated": {"dilate": True},
        "no_mask": {"mask": False},
        "Ueta": {"pm": np.array([13.7, 10.2])},
        "training_dipole": {"pm": np.array([11.623, 3.556])},
    }
    for ax, label in enumerate("EN"):
        for v in [-0.5, 0.5]:
            modes[f"{label}{v:+.1f}"] = {"origin": ORIGIN + v * np.eye(2)[ax]}
    pairs = [("02", "16"), ("14", "24")]
    archive = []
    for k, prods in FAMILIES.items():
        for prod in prods:
            (f,) = C.glob(prod + "_dr?.fits")
            h = fits.getheader(f)
            with f.open("rb") as fp:
                sha = hashlib.file_digest(fp, "sha256").hexdigest()
            archive.append(
                [
                    f.name,
                    h["PROPOSID"],
                    h["EXPSTART"],
                    h["EXPTIME"],
                    fits.getheader(f, "SCI")["ORIENTAT"],
                    h.get("FILTER1", h.get("FILTER", "")),
                    h.get("FILTER2", ""),
                    sha,
                ]
            )
    pd.DataFrame(
        archive,
        columns=[
            "product",
            "program",
            "mjd",
            "seconds",
            "orientat",
            "filter1",
            "filter2",
            "sha256",
        ],
    ).to_csv(ROOT / "products.csv", index=False)
    stars = []
    for a, b in pairs:
        stars.append(match_stars(a, b).reset_index().assign(pair=a + "-" + b))
        out["lobe" + a] = lobes(a, b)
    pd.concat(stars).to_csv(ROOT / "stars.csv", index=False, float_format="%.10g")
    variants = []
    for mode, kw in modes.items():
        for a, b in pairs:
            first, second = [prep(key, **kw) for key in (a, b)]
            z1, z2 = profile(*first), profile(*second)
            if mode == "nominal":
                for k, z in [(a, z1), (b, z2)]:
                    out["m" + k], out["c" + k] = pack(z)
                    if len(FAMILIES[k]) == 3:
                        for j in range(3):
                            x = profile(*prep(k, analyzer=j))
                            out[f"a{k}{j}"] = pack(x)[0][0]
                out["map" + a] = stamps(*first)
            t = cells(z1, z2, epoch(b) - epoch(a))
            p = opposed(t)
            variants.append(
                p[["low", "pa", "speed", "valid"]].assign(mode=mode, pair=a + "-" + b)
            )
        print(mode, flush=True)
    v = pd.concat(variants)
    # Geometry variants retain all paired shifts and validity flags.
    out["geometry"] = v.speed.to_numpy().reshape(len(modes), 2, -1)
    out["valid"] = v.valid.to_numpy().reshape(len(modes), 2, -1)
    out["labels"] = np.array(list(modes))
    bridge(out)
    np.savez_compressed(ROOT / "profiles.npz", **out)


if __name__ == "__main__":
    build()
