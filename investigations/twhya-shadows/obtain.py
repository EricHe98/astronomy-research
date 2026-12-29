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
    roots = [r for k in sys.argv[1:] for group in SETS[k] for r in group]
    assert roots
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(fetch, roots))
