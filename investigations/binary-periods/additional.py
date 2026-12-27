import sys
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
from census import old, C, ROOT

sys.path.insert(0, str(ROOT / "investigations/wd-velocity"))
import archive, velocities


def get(f):
    p = old / "spectra" / f
    if not p.exists():
        p = archive.S / f
    try:
        if not p.exists():
            archive.fetch(f)
        return f, archive.sha(p)
    except Exception as e:
        return f, str(e)[:120]


def download():
    d = pd.read_csv(C / "visits.csv")
    files = d.FILE.unique().tolist()
    with ThreadPoolExecutor(6) as t:
        out = dict(t.map(get, files))
    print(
        "visits",
        len(files),
        "complete",
        sum(len(z) == 64 for z in out.values()),
        flush=True,
    )
    pd.DataFrame(list(out.items()), columns=["name", "sha_or_error"]).to_csv(
        C / "files.csv", index=False
    )


def measure():
    out = []
    failed = []
    for r in pd.read_csv(C / "visits.csv").itertuples():
        p = old / "spectra" / r.FILE
        if not p.exists():
            p = archive.S / r.FILE
        if not p.exists():
            failed.append((r.FILE, "no file"))
            continue
        try:
            with velocities.fits.open(p) as h:
                site = h[0].header.get("OBSERVAT", "APO")
            for m in velocities.measure(velocities.read(p, r)):
                out.append(dict(id=int(r.id), file=r.FILE, site=site, **m))
        except Exception as e:
            failed.append((r.FILE, repr(e)))
    d = pd.DataFrame(out)
    d.to_csv(C / "v20.csv", index=False)
    print(
        len(d),
        d.site.value_counts().to_dict(),
        "failed visits",
        len(failed),
        failed[:3],
    )
    pd.DataFrame(failed, columns=["file", "reason"]).to_csv(
        C / "failed.csv", index=False
    )


def legacy():
    import requests
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation
    from astropy.utils import iers

    iers.conf.auto_download = False
    name = "spec-7303-57013-0864.fits"
    p = C / name
    if not p.exists():
        for host in [
            "https://data.sdss.org/sas/",
            "https://dr17.sdss.org/sas/",
            "https://dev-mirror.sdss.org/sas/",
        ]:
            try:
                r = requests.get(
                    host + "dr17/eboss/spectro/redux/v5_13_2/spectra/full/7303/" + name,
                    timeout=30,
                )
                if r.content.startswith(b"SIMPLE"):
                    p.write_bytes(r.content)
                    break
            except requests.RequestException:
                continue
    assert p.is_file()
    with velocities.fits.open(p) as h:
        print(
            archive.sha(p),
            len(h),
            h[0].header.get("PLUG_RA"),
            h[0].header.get("PLUG_DEC"),
        )
        print([i.name for i in h])
        sc = SkyCoord(133.220062, 51.712852, unit="deg")
        assert (
            sc.separation(
                SkyCoord(h[0].header["PLUG_RA"], h[0].header["PLUG_DEC"], unit="deg")
            ).arcsec
            < 2
        )
    archive.LEGACY.append(name)
    z = pd.DataFrame(velocities.measure(velocities.read(p)))
    tt = Time(
        z.t.values / 86400,
        format="mjd",
        scale="tai",
        location=EarthLocation.from_geodetic(-105.8203, 32.7803, 2788),
    )
    z["time"] = (tt.tdb + tt.light_travel_time(sc)).mjd
    z["site"] = "B"
    print(z[["time", "s", "v", "err", "good", "v0", "v1", "v2", "v3"]].round(4))
    z.to_csv(C / "legacy.csv", index=False)
    return z


if __name__ == "__main__":
    download()
    measure()
    legacy()
