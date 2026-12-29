"""Download STIS coronagraph associations from MAST. No pixel cuts in the downloader."""

import hashlib
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits

C = Path("../../data/cache")
SETS = {
    "jun": (["oec20" + k + "020" for k in "124"], ["oec2030" + k + "0" for k in "456"]),
    "dec": (["oec254020"], ["oec2530" + k + "0" for k in "456"]),
}
# Second mask to illuminate sectors hidden under the wider wedge.
SETS["barjun"] = (
    ["oec20" + k + "010" for k in "12"],
    ["oec2030" + k + "0" for k in "123"],
)
SETS["bardec"] = (["oec254010"], ["oec2530" + k + "0" for k in "123"])
for epoch, base, visits in [("mar23", "oen1", "24"), ("mar24", "of11", "14")]:
    SETS[epoch] = (
        [base + "0" + v + "010" for v in visits],
        [base + "030" + n + "0" for n in "12"],
    )
    SETS["bar" + epoch] = (
        [base + "0" + v + "040" for v in visits],
        [base + "030" + n + "0" for n in "567"],
    )

for epoch, visits, star in [("may15", "568", "7"), ("mar16", "124", "3")]:
    SETS[epoch] = (
        ["oco60" + v + "040" for v in visits],
        ["oco60" + star + "0" + n + "0" for n in "456"],
    )
    SETS["bar" + epoch] = (
        ["oco60" + v + "0" + n + "0" for n in "123" for v in visits],
        ["oco60" + star + "0" + n + "0" for n in "123"],
    )


def fetch(root):
    p = C / (root + "_crj.fits")
    if not p.is_file():
        for i in range(4):
            try:
                r = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file/",
                    params={"uri": "mast:HST/product/" + p.name},
                    timeout=(12, 90),
                )
                r.raise_for_status()
                tmp = p.with_suffix(".part")
                tmp.write_bytes(r.content)
                with fits.open(tmp) as f:
                    assert f[0].header["FILENAME"].lower() == p.name
                    assert f[0].header["INSTRUME"] == "STIS"
                    assert (
                        f[-1].fileinfo()["datLoc"] + f[-1].fileinfo()["datSpan"]
                        == tmp.stat().st_size
                    )
                tmp.replace(p)
                break
            except (OSError, requests.RequestException, AssertionError) as exc:
                if i == 3:
                    raise
                print(root, str(exc)[:95], flush=True)
                time.sleep(2**i)
    with fits.open(p) as f:
        h = f[0].header
        print(
            root,
            h["TARGNAME"],
            h["APERTURE"],
            f[1].data.shape,
            f[1].header.get("EXPTIME"),
            f[1].header["ORIENTAT"],
            flush=True,
        )
    return p


def extract(root):
    import numpy as np

    from stis import N

    p = C / (root + "_crj.fits")
    with fits.open(p) as f:
        h = f[1].header
        main = f[0].header
        assert main["ROOTNAME"].lower() == root and h["BUNIT"] == "COUNTS"
        y, x = [round(h["CRPIX" + k] - 1) for k in "21"]
        # GO 13753 used an offset from BAR10 to place each star at BAR5.
        # Its CRPIX is outside the subarray. Center on the actual BAR5 region.
        if main["PROPAPER"] == "BAR10":
            assert (
                int(main["PROPOSID"]) == 13753 and abs(main["POSTARG1"] - 17.486) < 0.1
            )
            x, y = 969, 50
        a = np.where(f[3].data == 0, f[1].data.astype(float) / h["EXPTIME"], np.nan)
        cut = np.pad(a, N, constant_values=np.nan)[y : y + 2 * N + 1, x : x + 2 * N + 1]
        info = {
            "id": root,
            "proposal": main["PROPOSID"],
            "target": main["TARGNAME"],
            "mjd": h["EXPSTART"],
            "seconds": h["EXPTIME"],
            "pa": h["ORIENTAT"],
            "stop": main["PROPAPER"],
            "origin": [x, y],
            "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
        }
    return info, cut.astype("f4")


def corner_rows():
    for year, base, visits in [(2023, "oen1", "24"), (2024, "of11", "14")]:
        for corner, m, n in [("LL", "020", "040"), ("LR", "030", "030")]:
            yield base + "03" + n, year, corner, "ref"
            for j, v in enumerate(visits):
                yield base + "0" + v + m, year, corner, "roll" + str(j + 1)


# Metadata-only exclusions in ESA Hubble TAP. Do not count these as downloaded stamps.
REJECTED = [
    ("oec204010", 59372.4448216088, 550.0),
    ("oen101010", 60013.4085872338, 1.536449),
    ("oen101020", 60013.421573148145, 1.536449),
    ("oen101030", 60013.42494128472, 1.50445),
    ("oen101040", 60013.42844834491, 3.072899),
    ("of1102010", 60381.581434375, 1.53645),
    ("of1102020", 60381.594420636575, 1.536449),
    ("of1102030", 60381.59778842593, 1.536449),
    ("of1102040", 60381.601295486114, 3.072899),
]


def extra(ledger, data):
    import numpy as np

    for root, year, corner, kind in corner_rows():
        p = C / (root + "_crj.fits")
        with fits.open(p) as f:
            h, s = f[0].header, f[1].header
            assert (
                h["ROOTNAME"].lower() == root
                and s["BUNIT"] == "COUNTS"
                and h["PROPAPER"] == "BAR10"
            )
            assert h["PROPOSID"] == (16785 if year == 2023 else 16991)
            x = 600 if corner == "LL" else 650
            assert np.sign(h["POSTARG1"]) == (-1 if corner == "LL" else 1)
            assert f[1].data.shape == (100, 1024)
            a = np.where(f[3].data == 0, f[1].data.astype(float) / s["EXPTIME"], np.nan)
            data[root] = a[:, x - 75 : x + 76].astype("f4")
            ledger.append(
                dict(
                    id=root,
                    year=year,
                    corner=corner,
                    kind=kind,
                    proposal=h["PROPOSID"],
                    target=h["TARGNAME"],
                    seconds=s["EXPTIME"],
                    mjd=s["EXPSTART"],
                    pa=s["ORIENTAT"],
                    origin=[x, 50],
                    stop=h["PROPAPER"],
                    sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                    group="corner",
                    role="star" if kind == "ref" else "disk",
                    status="retrospective",
                )
            )
    for item in ledger:
        if item["id"] == "oec204020":
            item["status"] = "rejected guide acquisition, saturated trail"
    for root, mjd, seconds in REJECTED:
        ledger.append(
            dict(
                id=root,
                mjd=mjd,
                seconds=seconds,
                group="metadata",
                role="disk",
                status="same failed acquisition as oec204020"
                if root == "oec204010"
                else "excluded short integration",
            )
        )


def bundle(keys, check=False):
    import json

    import numpy as np

    ledger = []
    data = {}
    for key in keys:
        for kind, roots in zip(["disk", "star"], SETS[key]):
            for root in roots:
                info, cut = extract(root)
                info.update(group=key, role=kind)
                assert info["stop"] == (
                    ("BAR10" if root.startswith("oco6") else "BAR5")
                    if key.startswith("bar")
                    else "WEDGEA1.0"
                )
                ledger.append(info)
                data[root] = cut
    extra(ledger, data)
    if check:
        assert json.loads(Path("visits.json").read_text(encoding="utf8")) == ledger
        with np.load("stamps.npz") as prior:
            assert set(prior.files) == set(data)
            for root, cut in data.items():
                np.testing.assert_array_equal(prior[root], cut)
        print("All STIS metadata, FITS hashes and unflagged cutouts agree.")
        return
    np.savez_compressed("stamps.npz", **data)
    Path("visits.json").write_text(
        json.dumps(ledger, allow_nan=False, indent=1) + "\n",
        encoding="utf8",
        newline="\n",
    )


if __name__ == "__main__":
    if sys.argv[1:] in (["--bundle"], ["--check"]):
        bundle(list(SETS), check=sys.argv[1] == "--check")
        sys.exit(0)
    C.mkdir(parents=True, exist_ok=True)
    roots = [
        r for k in sys.argv[1:] if k != "corners" for group in SETS[k] for r in group
    ]
    if "corners" in sys.argv[1:]:
        roots.extend(root for root, *_ in corner_rows())
    assert roots
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(fetch, roots))
