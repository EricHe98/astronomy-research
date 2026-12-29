"""Retrospective Gaia test of specific circular companions, not a planet search."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates

IDS = {"AB": 6212595980928732032, "C": 6212595980924278144}
MUSE = "ADP.2021-07-26T20:53:10.901"
M_AB, MSUN, PLX = 77.27, 1047.35, 27.60046  # Jupiter masses and mas
TC = 58314.5  # 15 July 2018, JD−2400000, approximate
PERIODS = (100, 400, 1000, 2000)
EPOCH = 57936.875


def collapse(g):
    def vec(text):
        return np.fromstring(text.strip("()"), sep=",")
    rows = []
    for row in g.itertuples():
        t = (vec(row.obs_time_tcb) + row.obs_time_bary_corr) / 86400e9 + 55197.5
        th, y, s = map(vec, [row.scan_pos_angle, row.centroid_pos_al, row.centroid_pos_error_al])
        valid = (s > 0) & np.isfinite(t + th + y + s + row.parallax_factor_al)
        valid[0] = False  # Sky Mapper
        if valid.sum() < 3:
            continue
        good = np.array([x.strip() == "true" for x in row.used_by_agis_al.strip("()").split(",")]) & valid
        def stats(m):
            mu = np.median(y[m])
            return mu, 1.2533 * max(np.median(s[m]), 1.4826 * np.median(abs(y[m]-mu))) / np.sqrt(m.sum())
        rows.append([np.median(t[valid]), np.median(th[valid]), row.parallax_factor_al,
                     *stats(good if good.sum() >= 3 else valid), good.sum(), *stats(valid)])
    return np.array(rows)


def design(x, floor=0.15, allccd=False):
    if allccd:
        x = x.copy()
        x[:, 3:5] = x[:, 6:8]
    else:
        x = x[x[:, 5] >= 3]
    t, th, par, y, s = x[:, :5].T
    dt = (t - EPOCH) / 365.25
    n, e = np.cos(np.deg2rad(th)), np.sin(np.deg2rad(th))
    plate = np.c_[n, e, dt*n, dt*e, par]
    return t, plate, y, np.hypot(s, floor)


def rebuild(folder):
    """Recreate summary arrays from the two epoch series and ESO white-light image."""
    import requests
    from astropy.io import fits

    folder.mkdir(parents=True, exist_ok=True)
    arrays = {}
    for key, sid in IDS.items():
        p = folder / f"{sid}.csv"
        if not p.exists():
            response = requests.get(
                "https://gea.esac.esa.int/data-server/data",
                params=dict(RETRIEVAL_TYPE="EPOCH_ASTROMETRY", ID=str(sid), RELEASE="Gaia DR4",
                            FORMAT="csv", DATA_STRUCTURE="DATAMODEL_GAIA", VALID_DATA="false"),
                timeout=180)
            response.raise_for_status()
            assert response.content.startswith(b"solution_id,source_id")
            p.write_bytes(response.content)
        d = pd.read_csv(p)
        assert (d.source_id == sid).all() and d.transit_id.is_unique
        assert not (d.multipeak | d.blended).any()
        arrays[key] = collapse(d.sort_values("transit_id"))
    path = folder / (MUSE.replace(":", "_") + ".fits")
    if not path.exists():
        response = requests.get("https://dataportal.eso.org/dataPortal/file/" + MUSE, timeout=90)
        response.raise_for_status()
        assert response.content.startswith(b"SIMPLE")
        path.write_bytes(response.content)
    with fits.open(path) as h:
        assert h[0].header["PRODCATG"] == "ANCILLARY.IMAGE.WHITELIGHT"
        image, header = h[1].data, h[1].header
        assert np.unravel_index(np.nanargmax(image), image.shape) == (166, 167)
        cd = [[header[f"CD{i}_{j}"] for j in (1, 2)] for i in (1, 2)]
        np.testing.assert_allclose(np.array(cd)*3600000, [[-25.19, 0], [0, 25.42]])
        arrays["image"] = image[156:177, 157:178].copy()
    np.savez_compressed(folder / "sky.npz", **arrays)
    with np.load("sky.npz") as old:
        for k, a in arrays.items():
            np.testing.assert_allclose(old[k], a, atol=1e-7, rtol=0)


def reflex(period, mass):
    """Angular semimajor axis in mas, dark object of given Jupiter mass."""
    return PLX * ((period/365.25)**2 * (M_AB + mass)/MSUN)**(1/3) * mass/(M_AB + mass)


def constraints(x, allccd=False, floor=0.15, inner=False, report=False):
    t, a, y, s = design(x, floor, allccd)
    if inner:
        ph = (t - EPOCH) * 2*np.pi/20.897782
        a = np.column_stack([a] + [a[:, :2] * f(k*ph[:, None])
                                    for f in (np.cos, np.sin) for k in (1, 2)])
    b = a/s[:, None]
    q = np.linalg.qr(b)[0]

    def project(v):
        v = v/s[:, None]
        return v - q@(q.T@v)

    r = project(y[:, None]).ravel()
    plate = np.linalg.lstsq(b, y/s, rcond=None)[0]
    curv = project(a[:, :2] * (0.5*((t-EPOCH)/365.25)**2)[:, None])
    acc = np.linalg.lstsq(curv, r, rcond=None)[0]
    sig = np.sqrt(np.linalg.inv(curv.T@curv).diagonal())
    if report:
        print("visits, plate, chi2, acceleration (N,E), errors", len(y), plate, r@r, acc, sig)
    limits = []
    for p in PERIODS:
        ph = (t-EPOCH)*2*np.pi/p
        h = project(np.column_stack([a[:, :2]*f(ph[:, None]) for f in (np.cos, np.sin)]))
        m = np.linalg.lstsq(h, r, rcond=None)[0]
        # For any orientation, projected circular semimajor axis = largest
        # singular value. The joint 4-D Gaussian ellipsoid bounds its change
        # by the maximum Euclidean coefficient change (Frobenius norm).
        delta = np.sqrt(9.48773)/np.linalg.svd(h, compute_uv=False)[-1]
        limits.append(np.linalg.norm(m.reshape(2, 2), 2) + delta)
        if report:
            print("P, improvement, axis envelope", p, (h@m)@(h@m), limits[-1])

    def cost(light, mass=17.68, rho=103.43, pa=64.96):
        # True separation equals sky projection at the SINFONI epoch.
        # The orthogonal velocity projects with an unknown factor in [-1,1].
        period = np.sqrt((rho/PLX)**3 * MSUN/(M_AB+mass))
        ph = (t-TC)/365.25 * 2*np.pi/period
        n, e = a[:, :2].T
        angle = np.deg2rad(pa)
        along = np.cos(angle)*n + np.sin(angle)*e
        across = -np.sin(angle)*n + np.cos(angle)*e
        c, d = project(np.column_stack((along*np.cos(ph), across*np.sin(ph))) * rho).T
        k = light - mass/(mass+M_AB)
        remain = r - c*k
        kin = np.clip((d@remain)/(d@d), -abs(k), abs(k))
        return np.sum((remain-kin*d)**2) - r@r

    return np.r_[limits, cost(0), cost(0.1), cost(0.1, 15.58, 116.86)]


def core(image):
    """Halo-inclusive comparison in a one-pixel radius, no PSF subtraction."""
    y, x = np.indices(image.shape)
    mask = np.hypot(x-10, y-10) <= 2.5
    xc, yc = [np.average(v[mask], weights=image[mask]) for v in (x, y)]
    a = np.deg2rad(np.arange(360))
    dy, dx = np.mgrid[-10:11, -10:11]
    u, v = [k[dx**2+dy**2 <= 100]/10 for k in (dx, dy)]

    def aperture(rho):
        pts = [yc + rho/25.42*np.cos(a[:, None]) + v,
               xc - rho/25.19*np.sin(a[:, None]) + u]
        return map_coordinates(image, pts, order=1).mean(1)

    return np.array([(aperture(r)/aperture(0)).max() for r in (90, 103.43, 116.86)])


def check():
    with np.load("sky.npz") as z:
        x, wide, image = z["AB"], z["C"], z["image"]
    assert (len(x), len(wide)) == (85, 87)
    assert ((x[:,5]>=3).sum(), (wide[:,5]>=3).sum()) == (83, 85)
    a = constraints(x, report=True)
    w = constraints(wide, report=True)
    semesters = np.floor((x[:, 0]-56890)/182.625)
    trials = np.stack([constraints(x, allccd=True), constraints(x, floor=0.4),
                       constraints(x, inner=True)] +
                      [constraints(x[semesters != k]) for k in np.unique(semesters)])
    examples = [reflex(p, m) for p,m in zip(PERIODS, (10/317.83, 100/317.83, 1, 5))]
    print("circular envelopes, nominal dark, diluted and low-mass costs", a,
          "range", trials.min(0), trials.max(0), "examples", examples)
    print("MUSE core ratios", core(image))
    np.testing.assert_allclose(a[:5], [0.7164, 1.0691, 0.7557, 1.0738, 326.781], atol=0.001)
    np.testing.assert_allclose(a[5:], [74.596, 31.091], atol=0.001)
    np.testing.assert_allclose(trials[:, :4].max(0), [0.907, 1.347, 1.089, 1.412], atol=0.001)
    np.testing.assert_allclose(trials[:, 4:].min(0), [146.192, 31.496, 12.571], atol=0.001)
    np.testing.assert_allclose(examples, [0.001987, 0.049944, 0.290689, 2.231796], atol=1e-6)
    np.testing.assert_allclose(core(image), [0.12516, 0.08017, 0.05590], atol=1e-5)
    for series, ref in [(x, [-47.913, -118.914, 27.600]), (wide, [-45.035, -117.344, 27.365])]:
        _, design_matrix, y, err = design(series)
        b = np.linalg.lstsq(design_matrix/err[:, None], y/err, rcond=None)[0]
        np.testing.assert_allclose(b[2:], ref, atol=0.10, rtol=0)
    assert w[0] > a[0] and examples[3] > trials[:, 3].max()


if __name__ == "__main__":
    rebuild(Path("../../data/cache/2m1510"))
    check()
