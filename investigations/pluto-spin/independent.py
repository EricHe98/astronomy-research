from reduce import *
from forecast import IDS, LATE, LAST


def extfile(r):
    old = int(r["proposal"]) == 10786
    root = r["root"]
    dst = C / (root + ("_c0m.fits" if old else "_i2d.fits"))
    if not dst.exists():
        uri = ("mast:HST/product/" if old else "mast:JWST/product/") + dst.name
        for n in range(4):
            try:
                q = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file/",
                    params={"uri": uri},
                    timeout=(20, 180),
                )
                q.raise_for_status()
                with fits.open(io.BytesIO(q.content)) as hd:
                    h = hd[0].header
                    if old:
                        assert h["ROOTNAME"].lower() == root and h["EXPTIME"] == 100
                    else:
                        assert (
                            h["FILTER"] == r["filter"]
                            and h["TARGNAME"].upper() == "PLUTO"
                        )
                dst.write_bytes(q.content)
                break
            except Exception:
                if n == 3:
                    raise
                time.sleep(2 + n)
    return dst


def add(ids):
    with ThreadPoolExecutor(4) as pool:
        for i, p in enumerate(pool.map(extfile, list_of(ids))):
            if i % 15 == 0:
                print(i, p.name, flush=True)


def centers(h, v, old):
    if old:
        return locate(h, v)[:3]
    a = h["SCI"].data
    hd = h[0].header
    w = WCS(h["SCI"].header, h)
    xy = np.array(w.all_world2pix(hd["TARG_RA"], hd["TARG_DEC"], 0))
    pl = center(np.nan_to_num(a, nan=1.0), xy)
    sky = w.all_pix2world(*pl, 0)
    pos = w.all_world2pix(
        sky + v[10:16].reshape(3, 2) / [3600 * np.cos(np.deg2rad(sky[1])), 3600], 0
    )
    return pl, pos, point(a, pos[0])[:2]


def forced(a, p):
    patch, u = stamp(a, p, 7)
    d = np.hypot(X - (p - u)[0], Y - (p - u)[1])
    good = (d > 3.5) & (d < 6.5) & np.isfinite(patch)
    if good.sum() < 50 or not np.all(np.isfinite(patch[d < 3.5])):
        return np.full(4, np.nan)
    for i in range(3):
        cf = np.linalg.lstsq(DESIGN[good], patch[good], rcond=None)[0]
        r = patch - DESIGN @ cf
        scatter = 1.4826 * np.median(abs(r[good])) + 0.05
        good &= abs(r) < 3.5 * scatter
    return np.r_[
        [
            np.sum(np.nan_to_num(r) * np.clip(radius + 0.5 - d, 0, 1))
            for radius in (1.35, 1.9, 2.6)
        ],
        scatter,
    ]


def other(pid):
    geo = geometry(pid)
    old = pid == 10786
    rows = list_of([pid])
    ctl = []
    for row in rows:
        v = geo[row["root"]]
        with fits.open(extfile(row)) as h:
            a = h["SCI"].data
            pl, pos, cc = centers(h, v, old)
            for m in range(2):
                p = pos[m + 1]
                cen = point(a, p)
                # Common centroid offset estimated from WFPC2 trial fields. On the much
                # sharper Webb images use each satellite's own centroid and check Charon.
                offset = np.r_[0.30, 0.35] if old else cen[:2]
                f = forced(a, p + offset)

                def at(theta):
                    c, s = np.cos(theta), np.sin(theta)
                    b = pl + np.array([[c, -s], [s, c]]) @ (p - pl)
                    if np.linalg.norm(pos - b, axis=1).min() < 8:
                        return np.full(4, np.nan)
                    return forced(a, b + offset)

                ctrl = np.array([at(q) for q in np.deg2rad(np.arange(15, 360, 15))])
                ctl.append(
                    np.r_[
                        v,
                        m,
                        *cc,
                        *cen[:2],
                        *f,
                        *forced(a, p),
                        *forced(a, p + cc),
                        *ctrl[:, 1],
                    ]
                )
    np.save(C / f"other{pid}.npy", np.array(ctl))


"""Pack target, blank-sky, implant and independent-camera rows for offline replay."""
from hashlib import sha256


def bundle():
    out = paneldata()
    for pid in IDS + LATE + LAST:
        for kind in ("stats", "ap", "recover"):
            k = kind + str(pid)
            out[k] = np.load(C / f"{k}.npy")
        assert out["stats" + str(pid)].shape == (len(list_of([pid])), 49)
    for pid in (10786, 1658):
        out[f"other{pid}"] = np.load(C / f"other{pid}.npy")
        assert out[f"other{pid}"].shape == (2 * len(list_of([pid])), 57)
    # Science file identities in roster order. CARDS and checksums may change
    # on archive reprocessing. These record the product versions we used.
    out["source_sha256"] = np.array(
        [
            sha256(p.read_bytes()).hexdigest()
            for p in [image(r) for r in list_of(IDS + LATE + LAST)]
            + [extfile(r) for r in list_of([10786, 1658])]
        ],
        dtype="S64",
    )
    # Compare before replacing anything. A server-side calibration change
    # should be investigated, never silently substituted in the forecasts.
    np.savez_compressed(C / "rebuilt.npz", **out)
    with np.load(ROOT / "measurements.npz", allow_pickle=False) as archived:
        assert set(archived.files) == set(out)
        print(
            "Changed archive product hashes",
            int(np.sum(archived["source_sha256"] != out["source_sha256"])),
        )
        for name, result in out.items():
            if name != "source_sha256":
                np.testing.assert_allclose(
                    result,
                    archived[name],
                    rtol=1e-6,
                    atol=1e-6,
                    equal_nan=True,
                    err_msg=name,
                )
    print("Rebuilt all image measurements and controls")


if __name__ == "__main__":
    main(IDS + LATE + LAST)
    add([10786, 1658])
    for pid in (10786, 1658):
        other(pid)
    bundle()
