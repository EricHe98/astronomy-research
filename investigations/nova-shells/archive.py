"""Public ESA Gaia DR4 and MAST inputs. No downloads during offline replay."""

import gzip
import hashlib
import io
import time
import zipfile
from pathlib import Path

import numpy as np

C = Path("../../data/cache")
ESA = "https://gea.esac.esa.int/"
# Gaia IDs as strings throughout.
NOVA = {"sgr": "4048328906465571328", "del": "1817026669528976768"}
XY = {"sgr": (279.23681570, -28.92776489), "del": (305.87783936, 20.76767585)}
DAY0 = {"sgr": 57096.0, "del": 56518.0}
HST = {"sgr": 57940.25, "del": 57679.40}


def query(sql):
    import pandas as pd
    import requests

    C.mkdir(exist_ok=True, parents=True)
    p = C / (hashlib.sha256(sql.encode()).hexdigest()[:20] + ".csv")
    if not p.exists():
        par = {"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": sql, "FORMAT": "csv"}
        url = ESA + "tap-server/tap/"
        r = requests.get(url + "sync", params=par, timeout=70)
        if r.status_code != 200 or b"source_id" not in r.content[:320]:
            r = requests.post(
                url + "async",
                data={**par, "PHASE": "RUN"},
                allow_redirects=False,
                timeout=65,
            )
            r.raise_for_status()
            job = r.headers["Location"]
            for _ in range(70):
                time.sleep(4)
                state = requests.get(job + "/phase", timeout=45).text.strip()
                if state == "COMPLETED":
                    r = requests.get(job + "/results/result", timeout=80)
                    break
                if state in ("ERROR", "ABORTED"):
                    raise ValueError(
                        requests.get(job + "/error", timeout=40).text[:350]
                    )
            else:
                raise TimeoutError(job)
        r.raise_for_status()
        assert b"source_id" in r.content[:320] and len(r.content.splitlines()) > 1
        p.write_bytes(r.content)
    return pd.read_csv(p, dtype={"source_id": str})


def field(key):
    import pandas as pd

    x, y = XY[key]
    data = query(f"""select top 2400 source_id,ra,dec,phot_g_mean_mag as g,bp_rp,ruwe,
        distance(point('ICRS',ra,dec),point('ICRS',{x},{y})) as sep
        from gaiadr4.gaia_source
        where 1=contains(point('ICRS',ra,dec),circle('ICRS',{x},{y},0.45))
        and phot_g_mean_mag between 12 and 17 and ruwe<1.3 and ipd_frac_multi_peak=0
        and bp_rp between -0.4 and 2.5 order by sep""")
    data = data[(data.sep > 0.003) & (data.source_id != NOVA[key])]
    parts = []
    # Pair the bluest and reddest as well as intermediate-color comparators.
    for lo, hi in [(12, 13), (13, 14.3), (14.3, 16), (16, 17)]:
        a = (
            data[(data.g >= lo) & (data.g < hi)]
            .head(100)
            .sort_values(["bp_rp", "source_id"])
        )
        assert len(a) >= 8
        b = a.iloc[np.rint(np.linspace(0, len(a) - 1, 8)).astype(int)].copy()
        b["sample"] = [
            "response",
            "test",
            "test",
            "response",
            "response",
            "test",
            "test",
            "response",
        ]
        parts.append(b)
    return pd.concat(parts, ignore_index=True)


def unpack(raw):
    import pandas as pd

    if raw.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            parts = [z.read(k) for k in z.namelist() if k.endswith((".csv", ".csv.gz"))]
    else:
        parts = [raw]
    return pd.concat(
        [
            pd.read_csv(
                io.BytesIO(gzip.decompress(a) if a.startswith(b"\x1f\x8b") else a),
                dtype={"source_id": str, "transit_id": str},
            )
            for a in parts
        ],
        ignore_index=True,
    )


def gaia(ids, kind="EPOCH_IMAGE"):
    import requests

    C.mkdir(exist_ok=True, parents=True)
    p = C / (
        kind + "_" + hashlib.sha256(",".join(ids).encode()).hexdigest()[:16] + ".bin"
    )
    if p.exists():
        return unpack(p.read_bytes())
    for i in range(5):
        try:
            r = requests.get(
                ESA + "data-server/data",
                params={
                    "RETRIEVAL_TYPE": kind,
                    "ID": ",".join(ids),
                    "RELEASE": "Gaia DR4",
                    "FORMAT": "csv",
                    "DATA_STRUCTURE": "DATAMODEL_GAIA",
                    "VALID_DATA": "false",
                },
                timeout=(20, 160),
            )
            r.raise_for_status()
            z = unpack(r.content)
            assert set(z.source_id) == set(ids)
            p.write_bytes(r.content)
            return z
        except (
            OSError,
            KeyError,
            AttributeError,
            ValueError,
            AssertionError,
            zipfile.BadZipFile,
        ) as e:
            print("Retry", kind, ids[0], i, str(e)[:110], flush=True)
            if i == 4:
                raise
            time.sleep(3 + 5 * i)


def mast(name):
    import requests
    from astropy.io import fits

    C.mkdir(exist_ok=True, parents=True)
    p = C / name
    if not p.exists():
        for attempt in range(4):
            try:
                resp = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file/",
                    params={"uri": "mast:HST/product/" + name},
                    timeout=(25, 150),
                )
                resp.raise_for_status()
                raw = resp.content
                assert raw.startswith(b"SIMPLE") and len(raw) % 2880 == 0
                with fits.open(io.BytesIO(raw)) as h:
                    assert (
                        int(h[0].header["PROPOSID"])
                        == (14861 if name.startswith("odck") else 14787)
                        and h["SCI"].data.ndim == 2
                    )
                p.write_bytes(raw)
                break
            except (AssertionError, OSError, ValueError, KeyError):
                if attempt == 3:
                    raise
                time.sleep(5)
    return p


def wfc3(key, band):
    v = {"sgr": "01", "del": "02"}[key]
    return mast(f"hst_14787_{v}_wfc3_uvis_f{band}n_id9z{v}_drc.fits")


def blue_controls(key):
    """Retrospective blue standards beyond the original 0.45° fields."""
    import pandas as pd
    from scans import transit

    limits = [(12, 13), (13, 14.3)] if key == "sgr" else [(13, 14.3), (14.3, 16)]
    x, y = XY[key]
    standards, scans = [], []
    for lo, hi in limits:
        t = query(f"""select top 16 g.source_id,g.ra,g.dec,g.phot_g_mean_mag as g,
                g.bp_rp,g.ruwe,distance(point('ICRS',g.ra,g.dec),point('ICRS',{x},{y})) as sep
                from gaiadr4.gaia_source g
                where 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',{x},{y},5.0))
                and g.phot_g_mean_mag >= {lo} and g.phot_g_mean_mag < {hi}
                and g.ruwe<1.3 and g.ipd_frac_multi_peak=0 and g.bp_rp between -0.6 and 0.15
                order by sep""")
        # Keep the four bluest per bin, excluding local controls by distance.
        stars = t[t.sep > .45].sort_values(["bp_rp", "source_id"]).head(4)
        assert len(stars) == 4
        batch = stars.source_id.tolist()
        for r in gaia(batch).itertuples():
            a = transit(r, len(standards)*4 + batch.index(r.source_id))
            if a[8] == 0:
                scans.append((r.transit_id, a))
        standards.append(stars)
    stars = pd.concat(standards)
    scans.sort(key=lambda item: item[0])
    # Store only usable blue comparison transits, retaining the raw identifiers.
    return {key+"blueids": stars.source_id.to_numpy(dtype="U20"),
            key+"bluebp": stars.bp_rp.to_numpy(),
            key+"bluetid": np.array([tid for tid, _ in scans]),
            key+"blue": np.stack([a for _, a in scans]).round(7)}


def build():
    """Re-extract compact offline inputs. All raw downloads stay under C."""
    from hubble import stamps
    from radio import cutout
    from scans import table
    from spectra import strips

    pack = {}
    phot = gaia(list(NOVA.values()), kind="EPOCH_PHOTOMETRY").set_index("transit_id")
    assert phot.index.is_unique
    for k, source in NOVA.items():
        stars = field(k)
        pack.update(blue_controls(k))
        pack[k + "ids"] = np.asarray([source, *stars.source_id], dtype="U20")
        pack[k + "stars"] = stars[["ra", "dec", "g", "bp_rp", "ruwe", "sep"]].to_numpy(
            dtype=float
        )
        for label in ("ref", "nova"):
            tid, a = table(k, label == "nova")
            assert len(tid) == len(np.unique(tid)) and tid.dtype.kind == "U"
            pack[k + label] = a
            pack[k + label + "tid"] = tid
        t = phot.reindex(pack[k + "novatid"])
        pack[k + "color"] = (t.bp_mag - t.rp_mag).to_numpy()
        for band in (502, 657):
            z, pos = stamps(k, band)
            pack[k + str(band)] = z
            pack[k + str(band) + "xy"] = pos
    pack["wave"], pack["strip"], pack["dq"] = strips()
    pack["alma"], pack["beam"] = cutout()
    return pack


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--write", action="store_true", help="Replace the reduced offline evidence"
    )
    if ap.parse_args().write:
        np.savez_compressed("packet.npz", **build())
    else:
        with np.load("packet.npz", allow_pickle=False) as expected:
            actual = build()
            assert set(expected.files) == set(actual)
            for k, v in actual.items():
                if v.dtype.kind == "f":
                    np.testing.assert_allclose(
                        v, expected[k], rtol=1.0e-7, atol=2.0e-7, err_msg=k
                    )
                else:
                    np.testing.assert_array_equal(v, expected[k], err_msg=k)
        print("Public extraction matches offline inputs.")
