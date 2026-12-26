"""J2307 follow-up data. Only the two latest nights contribute to Sloan selection."""

import gzip

import numpy as np
import requests
from gas_archive import S, getfile, sources
from gas_sample import BASE, SDSS, D, fetch, fits, sha

P = D / "j2307"
P.mkdir(exist_ok=True)
TARGET = 39627790546378313
DESI = "coadd-main-bright-18838.fits"
OLD = ["0381-51811-0425", "4209-55478-0518"]
VISIT = "mwmVisit-0.8.1-70865248.fits"
MJD = [51811, 55478, 57303, 59481, 59847, 60612]
LABELS = ["SDSS 2000", "BOSS 2010", "LAMOST 2015", "DESI 2021", "SDSS-V 2022", "SDSS-V 2024"]
META = ["gaia", "ls", "catwise", "las"]
ra, dec = 346.97057620, -0.03539657


def metadata():
    # Small cones include possible contaminating sources. Keep the input identifiers as strings.
    def tap(q):
        return dict(REQUEST="doQuery", QUERY=q, LANG="ADQL", FORMAT="csv")

    for name, db in [
        ("gaia", "gaiadr4.gaia_source"),
        ("catwise", "catwise_2020"),
        ("las", "ukidss_dr11plus.lassource"),
        ("ls", "ls_dr10.tractor"),
    ]:
        f = P / (name + ".csv")
        if f.exists():
            continue
        if name in ("gaia", "catwise"):
            url = (
                "https://gea.esac.esa.int/tap-server/tap/sync"
                if name == "gaia"
                else "https://irsa.ipac.caltech.edu/TAP/sync"
            )
            lim = 500 if name == "gaia" else 100
            a = tap(
                f"select top {lim} * from {db} where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{dec},{35 / 3600.0}))"
            )
            h = {}
        else:
            url = "https://datalab.noirlab.edu/query/query"
            sql = f"select * from {db} where ra between {ra - 0.003} and {ra + 0.003} and dec between {dec - 0.003} and {dec + 0.003} limit 100"
            a = {"sql": sql, "ofmt": "csv", "async": "False", "profile": "default"}
            h = {"X-DL-AuthToken": "anonymous.0.0.anon_access"}
        r = requests.get(url, params=a, headers=h, timeout=(25, 150))
        r.raise_for_status()
        assert "ra" in r.text.splitlines()[0].split(",")
        f.write_bytes(r.content)


DESI_FRAME = "cframe-z2-00101427.fits.gz"
BOSS_PLATE = "spPlate-4209-55478.fits"


def frames():
    path = "spectro/redux/iron/exposures/20210923/00101427/" + DESI_FRAME
    fetch(
        P / DESI_FRAME,
        [
            u + path
            for u in [
                "https://data.desi.lbl.gov/public/dr1/",
                "https://webdav-hdfs.pic.es/data/public/DESI/DR1/",
            ]
        ],
        70730209,
        "aa71eafa101e0a59aeeb2dc5dc97993a608ddb960e10ef72a0e4a5a8fcf60520",
    )
    fetch(
        P / BOSS_PLATE,
        [u + "dr17/eboss/spectro/redux/v5_13_2/4209/" + BOSS_PLATE for u in reversed(SDSS)],
        111761280,
        "7688fac99e4add596ecfaa211f6cfb768af3e3aa2e4367076eb699e96642078d",
    )


DAILY = [
    (
        "spec-104616-59847-27021597929651403.fits",
        391680,
        "54df87b5ddf399214420a8c662299152539c7e9c3d9ac9044da6ab857dc3c497",
    ),
    (
        "spec-104616-60612-63050395069345947.fits",
        385920,
        "ceef41fab25010525a8353cca61332229315c8592acc9cf94c36c73cfb639f6e",
    ),
]


def acquire():
    for name, size, digest in DAILY:
        mjd = name.split("-")[2]
        tail = f"dr20/spectro/boss/redux/v6_2_1/spectra/daily/lite/104XXX/104616/{mjd}/{name}"
        fetch(P / name, [u + tail for u in reversed(SDSS)], size, digest)
    frames()
    fetch(
        D.parent / "desi.csv.gz",
        ["https://zenodo.org/records/23453342/files/DESI_DR1_catalogue_1.0.csv.gz?download=1"],
        13550444,
        "b86d315dcee214d0fd49ecf1012f46e52306144a64da8baf079390b87403eaa5",
    )
    for key in OLD + ["70865248"]:
        getfile(key)
    suffix = "spectro/redux/iron/healpix/main/bright/188/18838/" + DESI
    fetch(
        P / DESI,
        [
            s + suffix
            for s in [
                "https://data.desi.lbl.gov/public/dr1/",
                "https://webdav-hdfs.pic.es/data/public/DESI/DR1/",
            ]
        ],
        665712000,
        "fa55b10261032997c0583cbcd67ba4873a4235ca97cde3f45107b47b354701fb",
    )
    for name, urls in [
        (VISIT, [u + BASE + "spectra/visit/52/48/" + VISIT for u in reversed(SDSS)]),
        ("lamost.fits", ["https://www.lamost.org/dr11/v2.0/spectrum/fits/367608207"]),
    ]:
        if (P / name).exists():
            continue
        for u in urls:
            try:
                r = requests.get(u, timeout=(30, 120))
                r.raise_for_status()
                b = gzip.decompress(r.content) if r.content[:2] == b"\x1f\x8b" else r.content
                if not b.startswith(b"SIMPLE") or len(b) % 2880:
                    continue
                (P / name).write_bytes(b)
                break
            except OSError:
                continue
        if not (P / name).exists():
            raise OSError(name)
    metadata()


def hashes():
    return {
        f.name: sha(f)
        for f in [
            P / DESI,
            P / DESI_FRAME,
            P / BOSS_PLATE,
            D.parent / "desi.csv.gz",
            P / VISIT,
            *[P / k for k, _, _ in DAILY],
            P / "lamost.fits",
            *[S / sources(k)[0] for k in OLD + ["70865248"]],
            *[P / (n + ".csv") for n in META],
        ]
    }


def desi_band(h, i, b="Z"):
    w = h[b + "_WAVELENGTH"].data.astype(float)
    y, iv, m = [h[b + "_" + k].data[i] for k in ["FLUX", "IVAR", "MASK"]]
    return w, y.astype(float), np.where(m == 0, iv.astype(float), 0), m


def spectra():
    for key in OLD:
        with fits.open(S / sources(key)[0]) as h:
            assert tuple(int(h[0].header[k]) for k in ["PLATEID", "MJD", "FIBERID"]) == tuple(
                map(int, key.split("-"))
            )
            d = h[1].data
            yield (
                10 ** d["loglam"].astype(float),
                d["flux"].astype(float),
                d["ivar"].astype(float),
                d["or_mask"],
            )
    with fits.open(P / "lamost.fits") as h:
        assert h[0].header["OBSID"] == 367608207 and h[0].header["VACUUM"]
        d = h[1].data[0]
        yield (
            d["WAVELENGTH"].astype(float),
            d["FLUX"].astype(float),
            d["IVAR"].astype(float),
            d["ORMASK"],
        )
    with fits.open(P / DESI) as h:
        i = np.where(h["FIBERMAP"].data["TARGETID"] == TARGET)[0].item()
        assert h["FIBERMAP"].data["COADD_NUMEXP"][i] == 1
        # Join non-overlapping camera ranges only for measuring other isolated features.
        parts = []
        for b, l, r in [("B", 3500, 5750), ("R", 5750, 7650), ("Z", 7650, 9900)]:
            a = desi_band(h, i, b)
            sel = (a[0] >= l) & (a[0] < r)
            parts.append(tuple(x[sel] for x in a))
        yield tuple(np.concatenate(k) for k in zip(*parts))
    # Use the BOSS daily wavelength solution. The Astra visit product can be
    # shifted by hundreds of km/s. It remains a reduction comparison only.
    for name, _, _ in DAILY:
        with fits.open(P / name) as h:
            d = h[1].data
            meta = h[2].data[0]
            assert meta["SDSS_ID"] == 70865248
            assert name == f"spec-104616-{meta['MJD']}-{meta['CATALOGID']}.fits"
            yield (
                10 ** d["loglam"].astype(float),
                d["flux"].astype(float),
                d["ivar"].astype(float),
                d["or_mask"],
            )


def astra_visits():
    with fits.open(P / VISIT) as h:
        e = h[1]
        wave = 10.0 ** (
            e.header["CRVAL"]
            + (np.arange(e.header["NPIXELS"]) + 1 - e.header["CRPIX"]) * e.header["CDELT"]
        )
        assert e.data["mjd"].tolist() == MJD[-2:] and (e.data["sdss_id"] == 70865248).all()
        for d in e.data:
            yield wave, d["flux"].astype(float), d["ivar"].astype(float), d["pixel_flags"]


if __name__ == "__main__":
    acquire()
    print(hashes())
    for name, (w, y, iv, m) in zip(LABELS, spectra(), strict=True):
        assert np.all(np.diff(w) > 0)
        print(name, len(w), np.sum((w > 8460) & (w < 8700) & (iv > 0)))
