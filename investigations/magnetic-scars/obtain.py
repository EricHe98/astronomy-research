from pathlib import Path
import requests, pandas as pd, numpy as np
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/scars"


def get(s):
    p = C / (str(s) + ".csv")
    if p.exists():
        return
    for retry in range(3):
        try:
            r = requests.get(
                "https://gea.esac.esa.int/data-server/data",
                params=dict(
                    RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
                    ID=str(s),
                    RELEASE="Gaia DR4",
                    DATA_STRUCTURE="DATAMODEL_GAIA",
                    FORMAT="csv",
                    VALID_DATA="false",
                ),
                timeout=55,
            )
            if r.content.startswith(b"solution_id"):
                p.write_bytes(r.content)
                print(s, len(r.content))
                return
            print(s, r.status_code, r.text[:95])
        except Exception as e:
            print(str(e)[:80])


def download(ids):
    C.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as e:
        list(e.map(get, ids))


def ztf():
    from signal2 import at

    for label, ra, dec, p0 in [
        ("0735", 113.95505, 20.95566, 0.300761705),
        ("1330", 202.7446, 30.49766, 0.08328701),
        ("1729", 262.4488, 75.66965, 0.04330065),
        ("1214", 183.737, -2.57, 0.84223619),
        ("0816", 124.66935, -31.1768, 8.902596),
    ]:
        path = C / ("z" + label + ".csv")
        if not path.exists():
            try:
                r = requests.get(
                    "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
                    params=dict(
                        POS=f"CIRCLE {ra} {dec} {(2 if label == '0735' else 5) / 3600}",
                        FORMAT="csv",
                        COLLECTION="ztf_dr24",
                    ),
                    timeout=80,
                )
                r.raise_for_status()
                path.write_bytes(r.content)
            except requests.RequestException as exc:
                print(label, "missing follow-up", exc)
                continue
        if label == "0735":
            from profile2 import best

            d = (
                pd.read_csv(path)
                .query('catflags==0 and filtercode=="zr"')
                .sort_values("hjd")
            )
            v = (
                d.hjd.values - 2400000.5,
                d.mag.median() - d.mag.values,
                np.hypot(0.01, d.magerr.values),
            )
            p, _ = best(v, p0, 1, 0.000045)
            print("0735 all r, targeted and tuned", len(d), at(*v, p0), p, at(*v, p))
        d = pd.read_csv(path).query("catflags==0 and magerr<.1").sort_values("hjd")
        for k, g in d.groupby("filtercode"):
            if len(g) < 8:
                continue
            t = g.hjd.values - 2400000.5
            y = -g.mag.values + g.mag.median()
            e = np.hypot(0.01, g.magerr.values)
            m = abs(y) < 0.2
            print(label, k, m.sum(), at(t[m], y[m], e[m], p0)[:2])


if __name__ == "__main__":
    download(pd.read_csv(HERE / "stars.csv", dtype=str).id.dropna())
    import space

    space.download()
    for n in (46, 91):
        space.cut(("lhs", 183.737, -2.57, n, 9))
    s = space.reduce().assign(name="wd")
    q = space.reduce("lhs", (183.736524, -2.569319, 358.654, -419.282)).assign(
        name="lhs"
    )
    pd.concat([s, q]).to_csv(HERE / "sectors.csv.gz", index=False)
    print(space.lines())
    ztf()
