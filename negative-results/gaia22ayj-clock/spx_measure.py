"""Independent, exposure-level SPHEREx scene fit at propagated Gaia positions."""

import io
from functools import lru_cache

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from infrared import POS, ROOT, bary, cone, field
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import map_coordinates, spline_filter
from spx import SP, products

SCALE = 3600 * np.array([np.cos(np.deg2rad(POS["ayj"][1])), 1.0])


@lru_cache
def scene():
    import requests

    path = ROOT / "gaia110.csv"
    if not path.exists():
        q = (
            "select source_id,ra,dec,ref_epoch,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag "
            "from gaiadr3.gaia_source where " + cone("ayj", 110 / 3600)
        )
        r = requests.post(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            data={"QUERY": q, "FORMAT": "csv", "LANG": "ADQL", "REQUEST": "doQuery"},
            timeout=100,
        )
        r.raise_for_status()
        path.write_bytes(r.content)
    a = pd.read_csv(path, dtype={"source_id": str})
    xy = (a[["ra", "dec"]].to_numpy() - POS["ayj"]) * SCALE
    pm = a[["pmra", "pmdec"]].fillna(0).to_numpy() / 1000
    r = np.linalg.norm(xy, axis=1)
    ids = np.argsort(r)
    assert a.source_id.iloc[ids[0]] == "5697000580270393088"
    assert a.source_id.iloc[ids[3]] == "5697000580269113856"
    # Force the WD and the bright star first. Include the two closer faint
    # stars, then other Gaia and infrared sources with independent centroids.
    choose = list(ids[[0, 3, 1, 2]])
    for j in ids[4:]:
        if r[j] < 62 and np.min(np.linalg.norm(xy[choose] - xy[j], axis=1)) > 4:
            choose.append(j)
    stars, vel = xy[choose], pm[choose]
    f = field("ayj").sort_values("w1mpro")
    for u in (f[["ra", "dec"]].to_numpy() - POS["ayj"]) * SCALE:
        if np.linalg.norm(u) < 62 and np.min(np.linalg.norm(stars - u, axis=1)) > 4.5:
            stars = np.vstack([stars, u])
            vel = np.vstack([vel, [0.0, 0.0]])
    return stars, vel


@lru_cache(maxsize=24)
def calibration(digest):
    raw = (
        fits.PrimaryHDU().header.tostring().encode("ascii") + (SP / (digest + ".cal")).read_bytes()
    )
    with fits.open(io.BytesIO(raw), memmap=False) as hdus:
        t = hdus["EPSF"].data
        w = hdus["WCS-WAVE"].data[0]
        return (
            t["XCENTER"].copy(),
            t["YCENTER"].copy(),
            t["EPSF"].copy(),
            RegularGridInterpolator(
                (w["Y"].astype(float), w["X"].astype(float)), w["VALUES"], bounds_error=False
            ),
        )


def measure(file):
    raw = file.read_bytes()
    with fits.open(io.BytesIO(raw[:-64]), memmap=False) as hdus:
        h = hdus[1].header
        img, flags, var = [hdus[i].data for i in [1, 2, 3]]
    assert h["TIMESYS"] == "UTC" and h["BUNIT"] == "MJy / sr"
    assert h["SURDLY"] == 3 and h["SURLIM"] == 77 and abs(h["TSAMP"]-1.5349) < 1e-6
    assert abs(h["XPOSURE"]-74*h["TSAMP"])<1e-4
    mjd = h["MJD-AVG"]
    rec = {
        "file": file.stem,
        "mjd": mjd,
        "det": int(h["DETECTOR"]),
        "fin": int(h["FINAST"]),
        "dt": h["XPOSURE"],  # elapsed first-to-last read. Use slope kernel in spectral.design.
        "status": "quality",
    }
    if not all(h[k] == "Pass" for k in ["L1DQAFLG", "L2DQAFLG"]):
        return rec
    w = WCS(h, naxis=2)
    stars, pm = scene()
    sky = POS["ayj"] + (stars + pm * ((mjd - 57388) / 365.25)) / SCALE
    pts = w.all_world2pix(sky, 0)
    x, y = pts[0]
    X, Y, psfs, grid = calibration(raw[-64:].decode())
    xc, yc = x + 1 - h["CRPIX1A"], y + 1 - h["CRPIX2A"]
    wl = grid([[yc + 1, xc + 1]])[0][0]
    if not np.isfinite(wl) or min(xc, yc, 2039 - xc, 2039 - yc) < 3.2:
        return dict(rec, status="edge")
    rec.update(wl=wl)
    diff = np.diff(w.all_pix2world([[x + 1, y], [x, y], [x, y + 1]], 0), axis=0) * SCALE
    conv = abs(np.linalg.det(diff)) * (np.pi / 648000) ** 2 * 1.0e12
    yy, xx = np.indices(img.shape)
    ok = (
        (np.hypot(xx - x, yy - y) < 12)
        & np.isfinite(img + var)
        & (var > 0)
        & ((flags.astype("i8") & ~(1 << 21)) == 0)
    )
    if ok.sum() < 145:
        return dict(rec, status="mask")
    order = np.argsort((X - xc) ** 2 + (Y - yc) ** 2)
    eps = spline_filter(psfs[order[0]].astype(float))

    # Restrict each compact kernel to its 7 x 7 neighbourhood, evaluating
    # directly at the detector pixel centres at 5x PSF oversampling.
    def render(p, width=1, kernel=eps):
        i, j = np.rint(p).astype(int).T
        ox, oy = np.meshgrid(np.arange(-3, 4), np.arange(-3, 4))
        u, v = i[:, None] + ox.ravel(), j[:, None] + oy.ravel()
        cen = (len(kernel) - 1) / 2
        z = map_coordinates(
            kernel,
            [cen + (v - p[:, 1, None]) * 5 / width, cen + (u - p[:, 0, None]) * 5 / width],
            prefilter=False,
        )
        z /= np.maximum(z.sum(axis=1, keepdims=True), 1.0e-12)
        valid = (u >= 0) & (u < img.shape[1]) & (v >= 0) & (v < img.shape[0])
        A = np.zeros((len(i), *img.shape))
        a, b = np.nonzero(valid)
        A[a, v[a, b], u[a, b]] = z[a, b]
        return A.reshape(len(i), -1).T

    P = render(pts)
    select = ok.ravel()
    frac = np.sum(P[select] ** 2, axis=0) / np.maximum(np.sum(P**2, axis=0), 1.0e-16)
    if frac[0] < 0.65 or frac[1] < 0.65:
        return dict(rec, status="core")
    inds = np.flatnonzero((frac > 0.25) & (np.linalg.norm(P, axis=0) > 0.1))
    pts = pts[inds]
    err = np.sqrt(var[ok]) * conv
    vec = img[ok] * conv / err
    plane = np.column_stack([np.ones(len(vec)), xx[ok] - x, yy[ok] - y])

    def design(cols):
        return np.column_stack([cols[select], plane]) / err[:, None]

    def fit(A):
        V = np.linalg.pinv(A.T @ A, hermitian=True, rcond=1e-11)
        return (V @ A.T) @ vec, V

    def gradients(pos):
        return np.column_stack(
            [
                (render(pos + step) - render(pos - step))[:, 0][select] / err / 0.04
                for step in np.eye(2) * 0.02
            ]
        )

    # A free centroid for the bright contaminant estimates translation.
    shift = np.zeros(2)
    for _ in range(2):
        A = np.column_stack([design(render(pts + shift)), gradients(pts[1:2] + shift)])
        b, V = fit(A)
        if b[1] < 10 * np.sqrt(max(V[1, 1], 0)) or b[1] <= 0:
            return dict(rec, status="reference")
        shift += b[-2:] / b[1]
    if np.linalg.norm(shift) > 0.4:
        return dict(rec, status="registration")
    pts += shift
    A = design(render(pts))
    b, V = fit(A)
    dual = V[0] @ A.T
    if V[0, 0] <= 0 or abs(dual @ A[:, 0] - 1) > 1.0e-5:
        return dict(rec, status="singular")
    chi = np.sum((vec - A @ b) ** 2) / (len(vec) - A.shape[1])

    def modified(q):
        alt = A.copy()
        alt[:, : q.shape[1]] = q[select] / err[:, None]
        return fit(alt)[0][0]

    fake = render(pts[:2] + [0.04, -0.04], kernel=spline_filter(psfs[order[1]].astype(float)))
    response = dual @ (fake[select] / err[:, None])
    # Retrospective astrometric and leakage tests. Gradient moments are in
    # microJy arcsec. Let the neighbor move independently of the WD.
    A2 = np.column_stack([A, gradients(pts[:1]), gradients(pts[1:2])])
    c, _ = fit(A2)
    J = (w.all_pix2world(pts[0] + np.eye(2), 0) - w.all_pix2world(pts[:1], 0)) * SCALE
    moments = c[-4:-2] @ J
    # Give the neighbor its own linearized width error as well as shifts.
    delta = (render(pts[1:2], 1.02) - render(pts[1:2], 0.98))[select, 0] / err
    flex = fit(np.column_stack([A, A2[:, -2:], delta]))[0]
    response_all = dual @ (
        render(pts + [0.04, -0.04], kernel=spline_filter(psfs[order[1]].astype(float)))[select]
        / err[:, None]
    )

    def control(j):
        idx = np.flatnonzero(inds == j)
        return b[idx[0]] if len(idx) else np.nan

    return dict(
        rec,
        status="ok",
        flux=b[0],
        bright=b[1],
        sigma=np.sqrt(V[0, 0]),
        flex=flex[0],
        east=moments[0],
        north=moments[1],
        mobile=c[0],
        contamination=np.sum(np.abs(response_all[1:] * b[1 : len(pts)])),
        dx=shift[0],
        dy=shift[1],
        chi=chi,
        wide=modified(render(pts[inds < 4], 1.06)),
        raw=modified(render(pts[inds < 4] - shift)),
        transfer=response[0],
        leak=response[1] * b[1],
        ctrl2=control(2),
        ctrl3=control(3),
        **{f"field_{j}": control(j) for j in range(4, 20)},
    )


if __name__ == "__main__":
    files = [SP / (k.rsplit(".", 1)[0] + ".cut") for k in products()]
    print("stars", len(scene()[0]), "products", len(files), flush=True)
    assert all(p.exists() for p in files)
    a = pd.DataFrame([measure(p) for p in files]).sort_values("mjd")
    # SPHEREx MJD-AVG is already mid-exposure. Undo the WISE-only correction.
    a["t"] = bary(a.mjd - 0.57 / 86400, "ayj")
    a.to_csv(SP / "epoch.csv", index=False)
    print(pd.crosstab(a.det, a.status))
    print(a.groupby("det")[["sigma", "chi", "transfer", "leak", "dx", "dy"]].median().round(3))
