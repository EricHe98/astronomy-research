from pathlib import Path
import hashlib,time,requests,gzip,io,zipfile
import numpy as np
import pandas as pd
from obtain import C,RA,DEC
ESA="https://gea.esac.esa.int/"
FIELD="""select top 20000 g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_photometry
from gaiadr4.gaia_source g join gaiadr4.all_source_flags f on g.source_id=f.source_id
where 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',81.60158,-68.78489,0.052))
order by g.source_id"""
def tap(query):
    C.mkdir(exist_ok=True, parents=True)
    fn = C / (hashlib.sha256(query.encode()).hexdigest()[:20] + ".csv")
    if not fn.exists():
        response = requests.post(
            ESA + "tap-server/tap/async",
            data={
                "LANG": "ADQL",
                "REQUEST": "doQuery",
                "FORMAT": "csv",
                "QUERY": query,
                "PHASE": "RUN",
            },
            allow_redirects=False,
            timeout=60,
        )
        response.raise_for_status()
        job = response.headers["Location"].replace("http:", "https:")
        for _ in range(180):
            time.sleep(4)
            r = requests.get(job + "/phase", timeout=45)
            r.raise_for_status()
            if r.text.strip() == "COMPLETED":
                break
            if r.text.strip() in ("ERROR", "ABORTED"):
                raise ValueError(requests.get(job + "/error", timeout=45).text[:800])
        else:
            raise TimeoutError(job)
        r = requests.get(job + "/results/result", timeout=90)
        r.raise_for_status()
        assert "source_id" in r.text.splitlines()[0].lower()
        fn.write_bytes(r.content)
    return pd.read_csv(fn, dtype={"source_id": str})


def get(ids, kind="EPOCH_PHOTOMETRY"):
    C.mkdir(exist_ok=True, parents=True)
    fn = C / (
        ("phot" if kind == "EPOCH_PHOTOMETRY" else kind)
        + hashlib.sha256(",".join(ids).encode()).hexdigest()[:20]
        + ".bin"
    )
    for i in range(5):
        try:
            if fn.exists():
                raw = fn.read_bytes()
            else:
                r = requests.get(
                    ESA + "data-server/data",
                    params={
                        "RETRIEVAL_TYPE": kind,
                        "ID": ",".join(ids),
                        "RELEASE": "Gaia DR4",
                        "FORMAT": "csv",
                        "DATA_STRUCTURE": "DATAMODEL_GAIA",
                        "VALID_DATA": "true",
                    },
                    timeout=(20, 210),
                )
                r.raise_for_status()
                raw = r.content
            if raw.startswith(b"PK"):
                with zipfile.ZipFile(io.BytesIO(raw)) as z:
                    chunks = [
                        z.read(f)
                        for f in z.namelist()
                        if f.endswith((".csv", ".csv.gz"))
                    ]
            else:
                chunks = [raw]
            d = pd.concat(
                [
                    pd.read_csv(
                        io.BytesIO(
                            gzip.decompress(x) if x.startswith(b"\x1f\x8b") else x
                        ),
                        dtype={"source_id": str, "transit_id": str},
                    )
                    for x in chunks
                ],
                ignore_index=True,
            )
            assert set(d.source_id) == set(ids)
            if not fn.exists():
                fn.write_bytes(raw)
            return d
        except Exception:
            if i == 4 or fn.exists():
                raise
            time.sleep(4 * (i + 1))



def field():
    stars=tap(FIELD)
    assert len(stars)<20000
    stars["east"]=(stars.ra-RA)*np.cos(np.radians(DEC))*3600
    stars["north"]=(stars.dec-DEC)*3600
    return stars[(stars.east.abs()<=121.8)&(stars.north.abs()<=121.8)].copy()

def sample():
    from concurrent.futures import ThreadPoolExecutor
    src=field()
    ids=list(src.loc[src.has_epoch_photometry,"source_id"])
    def part(k):
        data=get(ids[k:k+32])
        print(k,len(data),flush=True)
        return data
    with ThreadPoolExecutor(2) as pool:
        tab=pd.concat(list(pool.map(part,range(0,len(ids),32))),ignore_index=True)
    assert not tab.duplicated(["source_id","transit_id"]).any()
    return src,tab

if __name__=='__main__':
    stars,data=sample()
    print('Gaia field:',len(stars),len(data))
