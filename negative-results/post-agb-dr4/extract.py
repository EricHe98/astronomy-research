"""Exposure-resolved forced photometry. Flux and errors in microJy."""

import hashlib
import io
import sys
import time
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import map_coordinates, spline_filter

from archive import C, inventory, open_image
from scene import arc, places, scene

warnings.filterwarnings("ignore", category=FITSFixedWarning)


@lru_cache(maxsize=24)
def lookup(key):
    with fits.open(
        io.BytesIO(
            fits.PrimaryHDU().header.tostring().encode("ascii")
            + (C / (key + ".cal")).read_bytes()
        ),
        memmap=False,
    ) as f:
        return tables(f)


def tables(h):
    t = h["EPSF"].data
    w = h["WCS-WAVE"].data[0]
    return (
        t["XCENTER"].copy(),
        t["YCENTER"].copy(),
        t["EPSF"].copy(),
        RegularGridInterpolator(
            (w["Y"].astype(float), w["X"].astype(float)),
            w["VALUES"],
            bounds_error=False,
        ),
    )


def read_exposure(p):
    if p.suffix == ".cut":
        buf = p.read_bytes()
        with fits.open(io.BytesIO(buf[:-64]), memmap=False) as h:
            return (
                h[1].header,
                h[1].data,
                h[2].data,
                h[3].data,
                lookup(buf[-64:].decode()),
            )
    with open_image(p) as h:
        return (h[1].header, h[1].data, h[2].data, h[3].data, tables(h))


def measure(p, s, flags_only=False):
    hd, img, flags, var, tab = read_exposure(p)
    mj = hd["MJD-AVG"]
    assert hd["TIMESYS"] == "UTC"
    r = {
        "id": p.stem,
        "mjd": mj,
        "start": hd["MJD-BEG"],
        "end": hd["MJD-END"],
        "det": hd["DETECTOR"],
        "status": "quality",
        "finast": int(hd["FINAST"]),
    }
    if any(hd[k] != "Pass" for k in ["L1DQAFLG", "L2DQAFLG"]):
        r["status"] += "_" + hd["L1DQAFLG"] + "_" + hd["L2DQAFLG"]
        return r
    wc = WCS(hd, naxis=2)
    off = places(s, mj)
    pos = s["pos"]
    scale = arc(pos[1])
    pts = wc.all_world2pix(pos + np.vstack((off, s["blank"])) / scale, 0)
    x, y = pts[0]
    xc, yc = x + 1 - hd["CRPIX1A"], y + 1 - hd["CRPIX2A"]
    X, Y, psfs, grid = tab
    wl, bw = grid([[yc + 1, xc + 1]])[0]
    if not np.isfinite(wl) or min(x, y) < 0 or x >= img.shape[1] or y >= img.shape[0]:
        return dict(r, status="edge")
    r.update(wl=wl, bw=bw)
    jac = np.diff(wc.all_pix2world([[x + 1, y], [x, y], [x, y + 1]], 0), axis=0) * scale
    conv = abs(np.linalg.det(jac)) * (np.pi / 648000) ** 2 * 1e12
    yy, xx = np.indices(img.shape)
    rad = np.hypot(xx - x, yy - y)
    # FULLSAMPLE (12) is not usable for science. SOURCE (21) is
    # informational and the only bit permitted inside the fit.
    fullsample, source = 1 << 12, 1 << 21
    r["fullsample"] = int(((rad < 13) & ((flags & fullsample) != 0)).sum())
    r["truncated"] = int(min(xc, yc, 2039 - xc, 2039 - yc) < 3.2)
    core = rad < 1.5
    r["overflow"] = int((core & ((flags & 2) != 0)).sum())
    r["bloom"] = int((core & ((flags & (1 << 26)) != 0)).sum())
    if r["overflow"] or r["bloom"]:
        return dict(r, status="saturated")
    if r["finast"] != 0 or r["truncated"]:
        return dict(r, status="chip" if r["truncated"] else "astrometry")
    if flags_only:
        return dict(r, status="clear")
    ok = (
        (rad < 13)
        & np.isfinite(img + var)
        & (var > 0)
        & ((flags.astype("i8") & ~source) == 0)
    )
    if ok.sum() < 150:
        return dict(r, status="mask")
    eps = spline_filter(psfs[np.argmin((X - xc) ** 2 + (Y - yc) ** 2)].astype(float))
    center = (len(eps) - 1) / 2

    def render(loc, w=1.0, kernel=eps):
        u, v = (xx[None] - loc[:, 0, None, None]), (yy[None] - loc[:, 1, None, None])
        arr = map_coordinates(
            kernel, [center + 5 * v / w, center + 5 * u / w], order=3, prefilter=False
        )
        # Normalization is over the available stamp, before flag masking.
        # A chip-truncated template can therefore underestimate total flux.
        den = arr.sum(axis=(1, 2))
        return (arr / np.where(den > 0, den, 1)[:, None, None]).reshape(len(loc), -1).T

    sky = np.column_stack((np.ones(ok.size), (xx - x).ravel(), (yy - y).ravel()))[
        ok.ravel()
    ]
    noise = np.sqrt(var[ok].astype(float)) * conv
    data = img[ok].astype(float) * conv / noise

    def design(z):
        return np.column_stack((z[ok.ravel()], sky)) / noise[:, None]

    def solve(a, b):
        cov = np.linalg.pinv(a.T @ a, hermitian=True, rcond=1e-11)
        return cov @ (a.T @ b), cov

    p0 = render(pts)
    frac = np.sum(p0[ok.ravel()] ** 2, axis=0) / np.maximum(
        1e-14, np.sum(p0**2, axis=0)
    )
    r.update(power=frac[0])
    if frac[0] < 0.65:
        return dict(r, status="power")
    # Estimate a common translation using the two brightest comparison stars.
    # Other references are held out even for registration.
    ref = s["ctrl"][:2]
    shift = np.zeros(2)
    if len(ref):
        a = design(p0)
        deriv = (
            np.column_stack(
                [
                    ((render(pts[ref] + u) - render(pts[ref] - u)) / 0.04)[ok.ravel()]
                    for u in 0.02 * np.eye(2)
                ]
            )
            / noise[:, None]
        )
        b, V = solve(np.column_stack([a, deriv]), data)
        good = (
            (frac[ref] > 0.75)
            & (b[ref] > 10 * np.sqrt(np.maximum(V.diagonal()[ref], 0)))
            & (V.diagonal()[ref] > 0)
        )
        if good.any():
            shift = np.median(
                b[-2 * len(ref) :].reshape(2, -1)[:, good] / b[ref][good], axis=1
            )
            if np.linalg.norm(shift) > 0.25:
                shift *= 0
        r.update(nref=int(good.sum()))
    else:
        r.update(nref=0)
    r.update(dx=shift[0], dy=shift[1])
    pts += shift
    z = render(pts)
    a = design(z)
    b, V = solve(a, data)
    # No clipping on the target, comparison, or injection cores.
    protect = (
        np.min(
            np.linalg.norm(
                pts[np.r_[0, s["ctrl"], np.arange(len(off), len(pts))]][:, None, :]
                - np.column_stack([xx[ok], yy[ok]])[None, :, :],
                axis=2,
            ),
            axis=0,
        )
        < 3
    )
    keep = (np.abs(data - a @ b) < 6) | protect
    a = a[keep]
    d = data[keep]
    b, V = solve(a, d)
    e = np.sqrt(np.maximum(V.diagonal(), 0))
    # Projection of a pure target through the fit must be unity.
    dual = V[0] @ a.T
    if e[0] <= 0 or abs(dual @ a[:, 0] - 1) > 0.0001:
        return dict(r, status="singular")
    chi = np.sum((d - a @ b) ** 2) / max(1, len(d) - len(b))
    r.update(status="ok", flux=b[0], err=e[0] * max(1, chi**0.5), chi=chi)
    close = np.flatnonzero((s["rad"] > 0) & (s["rad"] < 12))
    r["nclose"] = len(close)
    r["corr"] = float(
        np.max(abs(V[0, close] / (e[0] * np.maximum(e[close], 1e-10))), initial=0.0)
    )
    r["leak_flux"] = 0.0
    # PSF mismatch and 0.3 arcsec pointing envelope, including the neighbour.
    core = np.r_[0, close]

    def altered(arr):
        aa = a.copy()
        aa[:, core] = (arr[ok.ravel()] / noise[:, None])[keep]
        return solve(aa, d)[0][0]

    r["wide"] = altered(render(pts[core], 1.06))
    r["jitter"] = max(
        abs(altered(render(pts[core] + v)) - b[0]) for v in np.eye(2) * 0.05
    )
    # An adjacent focal-plane ePSF, an offset centroid and a real background.
    # Compare recovered increments to avoid counting the real source as a fake.
    j = np.argsort((X - xc) ** 2 + (Y - yc) ** 2)[1]
    fake = render(
        pts[:1] + np.array([0.04, -0.04]), kernel=spline_filter(psfs[j].astype(float))
    )
    r["transfer"] = dual @ ((fake[ok.ravel(), 0] / noise)[keep])
    # At fixed accepted pixels the linear operator gives the change
    # per injected microJy. Apply each coefficient to its own fitted flux.
    kernel = spline_filter(psfs[j].astype(float))
    if len(close):
        injected = render(pts[close] + [-0.04, 0.04], kernel=kernel)
        response = dual @ ((injected[ok.ravel()] / noise[:, None])[keep])
        r["leak_flux"] = float(np.sum(np.abs(response * b[close])))
        # Preserve terms so the sum and source order are auditable offline.
        r["neighbours"] = "|".join(
            f"{i}:{u:.9g}:{f:.9g}"
            for i, u, f in zip(close, response, b[close], strict=True)
        )
    if (
        frac[len(off)] > 0.7
        and int(hashlib.sha256(p.stem.encode()).hexdigest()[:6], 16) % 8 == 0
    ):
        blank = render(pts[len(off) : len(off) + 1] + [-0.04, 0.04], kernel=kernel)
        r["blank_transfer"] = (V[len(off)] @ a.T) @ (
            (blank[ok.ravel(), 0] / noise)[keep]
        )
    for k in range(3):
        j = len(off) + k
        if frac[j] > 0.7 and e[j] > 0:
            r[f"blank{k}"] = b[j]
            r[f"be{k}"] = e[j] * max(1, chi**0.5)
    for k, j in enumerate(s["ctrl"]):
        if frac[j] > 0.7 and e[j] > 0:
            r[f"star{k}"] = b[j]
            r[f"se{k}"] = e[j] * max(1, chi**0.5)
    return r


def files(n):
    urls = inventory(n)
    paths = {
        p.stem: p for p in (C / n / "spx").glob("*") if p.suffix in (".cut", ".fits")
    }
    return [paths.get(Path(u).stem) for u in urls]


def run(n, partial=False):
    out = C / n / "fits.csv"
    if not partial and out.exists():
        return True
    if not all((C / n / (k + ".csv")).exists() for k in ["wise", "mass", "irac"]):
        return False
    if not (C / n / "qr3_gaia.xml").exists():
        return False
    ps = files(n)
    if not partial and (None in ps or not ps):
        return False
    t = time.time()
    s = scene(n)
    z = pd.DataFrame([measure(p, s) for p in ps if p])
    print(
        n,
        len(ps),
        len(z),
        z.status.value_counts().to_dict(),
        round(time.time() - t, 1),
        flush=True,
    )
    if None in ps:
        out = C / n / "partial.csv"
    z.to_csv(out, index=False)
    return True


if __name__ == "__main__":
    from archive import priority

    for n in sys.argv[1:] or priority:
        if not run(n):
            raise RuntimeError("Incomplete inputs for " + n)
