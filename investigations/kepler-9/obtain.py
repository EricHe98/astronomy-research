"""Fetch published predictions and mission products. No network on import."""

from pathlib import Path
import hashlib, re, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import requests
from astropy.io import fits

CACHE = Path("../../data/cache/kepler-9")
LC = "https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=kepler/public/lightcurves/0033/003323887/"
KOINET = "https://arxiv.org/pdf/1807.00007v1"


def get(url, name, kind="fits"):
    CACHE.mkdir(parents=True, exist_ok=True)
    p = CACHE / name
    if not p.exists():
        for i in range(4):
            try:
                r = requests.get(url, timeout=100)
                r.raise_for_status()
                assert r.content.startswith(dict(pdf=b"%PDF", fits=b"SIMPLE")[kind])
                if kind == "fits":
                    import io

                    with fits.open(io.BytesIO(r.content)) as h:
                        assert len(h[1].data)
                p.write_bytes(r.content)
                break
            except Exception:
                if i == 3:
                    raise
                time.sleep(2 + 3 * i)
    return p


def kepler():
    r = requests.get(LC, timeout=45)
    r.raise_for_status()
    names = sorted(set(re.findall(r"kplr003323887-\d+_llc.fits", r.text)))
    assert len(names) == 17, names

    def read(n):
        with fits.open(
            get(
                "https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/0033/003323887/"
                + n,
                n,
            )
        ) as h:
            q = h[0].header["QUARTER"]
            assert h[0].header["KEPLERID"] == 3323887
            a = h[1].data
            assert h[1].header["BJDREFI"] == 2454833
            return np.column_stack(
                [
                    np.full(len(a), q),
                    a["TIME"] + 4833,
                    a["PDCSAP_FLUX"],
                    a["SAP_FLUX"],
                    a["SAP_QUALITY"],
                ]
            )

    with ThreadPoolExecutor(4) as pool:
        arr = np.vstack(list(pool.map(read, names)))
    np.save(CACHE / "kepler.npy", arr)
    print(len(arr), np.unique(arr[:, 0], return_counts=True))


def paper():
    """Read numerical predictions from Freudenthal et al. Table A.1 and Fig. 5."""
    from pypdf import PdfReader

    pdf = PdfReader(get(KOINET, "koinet.pdf", "pdf"))
    tab = (
        "\n".join(p.extract_text() for p in pdf.pages[-2:])
        .split("Kepler-9b:")[1]
        .split("Kepler-9c:")
    )
    rows = []
    for j, (im, col) in enumerate((("/Im7", "1 0 0 RG"), ("/Im8", "0 0 1 RG"))):
        raw = pdf.pages[10]["/Resources"]["/XObject"][im].get_data().decode("latin1")
        # Last two colored paths are the nominal impact parameter and duration.
        curves = []
        for i, p in enumerate(raw.split(col)[-2:]):
            path = p.split("\nS")[0]
            x, y = np.array(re.findall(r"(\d+\.\d+) (\d+\.\d+) [ml]", path), float).T
            assert len(x) > 390 and np.all(np.diff(x) >= 0)
            # Axes from tick coordinates (2010, 2015), impact (.2, .4)/(.6,.8),
            # duration in hours (4.00,4.25)/(0,2).
            xx = 51544.5 + 365.25 * (
                10 + (x - 88.700747) * 5 / (112.604442 - 88.700747)
            )
            if i == 0:
                yy = (
                    0.2 + (y - 206.477497) * 0.2 / 35.766215
                    if j == 0
                    else 0.6 + (y - 174.589228) * 0.2 / 32.216551
                )
            else:
                yy = (
                    4 + (y - 57.117528) * 0.25 / 29.816787
                    if j == 0
                    else (y - 56.48419) * 2 / 44.504293
                )
            curves.append((xx, yy))
        pred = {
            int(e): (float(t), int(err) * 0.0001)
            for e, t, err in re.findall(r"(\d+) (\d{5}\.\d+)p(\d+)q", tab[j])
        }
        early = 76 if j == 0 else 38
        for e in range(1, early + 1):
            pred[e] = (
                [54977.24962, 54969.30566][j] + (e - 1) * [19.246, 38.946][j],
                0.0,
            )
        for e, (t, err) in sorted(pred.items()):
            if e > early and e not in (
                [194, 211, 231, 232, 233, 249, 250, 251, 287, 288, 289]
                if j == 0
                else [97, 105, 115, 124, 143]
            ):
                continue
            rows.append(
                [j, e, t - 50000, err, *[np.interp(t, x, y) for x, y in curves]]
            )
    assert len(rows) == 130
    np.savetxt(
        "prediction.csv",
        rows,
        delimiter=",",
        header="planet,epoch,bjd_minus_2450000,err_d,impact,T14_h",
        comments="",
        fmt=["%d", "%d", "%.5f", "%.4f", "%.5f", "%.5f"],
    )


if __name__ == "__main__":
    paper()
    kepler()
