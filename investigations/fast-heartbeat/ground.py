"""Sky Patrol. Equal night weight even when two cameras both observed."""

from obtain import C
import numpy as np
import pandas as pd
import io, json
from spatial import PER, T0, phase

ID = 92728412
IDS = [ID, 92728414, 92728265, 92728406, 92728166]
F25 = 0.762049
WINDOWS = [(1200, 1900), (1900, 2700), (2700, 3500), (3500, 4300)]


def validate(raw, s, product):
    tab = pd.read_csv(io.BytesIO(raw), comment="#")
    if product == "sub":
        assert set(tab.source_id) == {s} and set(tab["product"]) == {"sub"}
    else:
        meta = next(
            line for line in raw.decode().splitlines() if line.startswith("# object: ")
        )
        assert json.loads(meta.partition(": ")[2])["star_id"] == s
    assert len(tab) > 2000 and "bjd" in tab and "camera" in tab


def read(s=ID, product="default", band="g"):
    raw = (C / f"asas-{s}-{product}.csv").read_bytes()
    validate(raw, s, product)
    d = pd.read_csv(io.BytesIO(raw), comment="#").rename(
        columns={"native_quality": "quality", "flux_mjy": "flux"}
    )
    # Common cutoff before the live tail. All four planned intervals end by 4300.
    d = d[(d.quality == 0) & (d.band == band) & (d.bjd < 2457000 + 4364)].copy()
    d["t"] = d.bjd - 2457000
    d["night"] = np.floor(d.t).astype(int)
    return d.groupby(["camera", "night"], as_index=False)[["t", "flux"]].mean()


def design(t, f):
    z = np.outer(t - T0, np.atleast_1d(f)) * 2 * np.pi
    return np.column_stack([np.cos(z), np.sin(z)])


def fit(d, win, mask=(-0.05, 0.20), order=5, freq=F25):
    p = phase(d.t)
    a = d[(d.t >= win[0]) & (d.t < win[1]) & ((p < mask[0]) | (p > mask[1]))]
    t, y = a.t.to_numpy(), a.flux.to_numpy()
    w = 1 / np.sqrt(a.groupby("night").t.transform("size").to_numpy())
    cycle = np.round((t - T0) / PER)
    U = np.column_stack(
        [
            pd.get_dummies(a.camera, dtype=float),
            design(t, np.arange(1, order + 1) / PER),
        ]
    )
    X = w[:, None] * np.column_stack([U, design(t, freq)])
    inv = np.linalg.pinv(X)
    b = inv @ (y * w)
    amp = np.linalg.norm(b[-2:])
    # Cluster sandwich at the orbital-cycle scale, radial projection. Separately
    # bootstrap clusters below since phases are poorly determined at low amplitude.
    r = y * w - X @ b
    D = (inv[-2:] * r) @ pd.get_dummies(cycle, dtype=float).to_numpy()
    n = D.shape[1]
    cov = D @ D.T * n / (n - 1)
    return dict(
        b=b[-2:],
        amp=amp,
        cov=cov,
        sd=np.sqrt(b[-2:] @ cov @ b[-2:]) / amp,
        count=a.night.nunique(),
        n=n,
        t=t,
        w=w,
        cycle=cycle,
        X=X,
        y=y * w,
        r=r,
    )


def resample(z, rng, n=1024):
    c, k = np.unique(z["cycle"], return_inverse=True)
    alpha = rng.multinomial(len(c), np.ones(len(c)) / len(c), size=n)[:, k]
    X, y = z["X"], z["y"]
    return np.array(
        [
            np.linalg.lstsq(X * np.sqrt(w[:, None]), y * np.sqrt(w), rcond=1e-9)[0][-2:]
            for w in alpha
        ]
    )


def scan(z, f):
    # Residualize both trial columns and data on the same nuisance design.
    U = z["X"][:, :-2]
    X = design(z["t"], f) * z["w"][:, None]
    X -= U @ (np.linalg.pinv(U) @ X)
    M = X.reshape(len(X), 2, -1).transpose(2, 0, 1)
    gram = M.transpose(0, 2, 1) @ M
    b = np.linalg.solve(gram, (M.transpose(0, 2, 1) @ z["y"])[:, :, None])[:, :, 0]
    return np.linalg.norm(b, axis=1), np.einsum("ni,nij,nj->n", b, gram, b)


def measure(d, **kwargs):
    early, late = [fit(d, WINDOWS[j], **kwargs) for j in (0, 3)]
    rng = np.random.default_rng(241723)
    boot = np.array([np.linalg.norm(resample(z, rng), axis=1) for z in (early, late)])
    delta = early["amp"] - late["amp"]
    return [early, late], delta, np.std(boot[0] - boot[1], ddof=1)


def retrieve():
    import requests
    from concurrent.futures import ThreadPoolExecutor

    C.mkdir(exist_ok=True, parents=True)
    for root, params in [("ecl", "I"), ("hb", "I_o4"), ("hb", "V_o4")]:
        for name in (["15664", "15785"] if root == "ecl" else ["0254"]):
            dest = C / (f"{name}.dat" if root == "ecl" else f"ogle-{params}.dat")
            if dest.exists():
                continue
            url = f"https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/{root}/phot/{params}/OGLE-LMC-{root.upper()}-{name}.dat"
            r = requests.get(url, timeout=35)
            r.raise_for_status()
            assert len(r.content) > 2500
            dest.write_bytes(r.content)

    def one(key):
        s, kind = key
        dest = C / f"asas-{s}-{kind}.csv"
        if dest.exists():
            return
        params = dict(
            band="all", cols="lean", rows="all", aperture="default", format="csv"
        )
        if kind == "sub":
            params["product"] = "sub"
        r = requests.get(
            f"https://asassn-v3.ifa.hawaii.edu/v3/stars/{s}/lc",
            params=params,
            timeout=100,
        )
        r.raise_for_status()
        if not r.content.startswith(b"#"):
            raise ValueError(s)
        validate(r.content, s, kind)
        dest.write_bytes(r.content)

    with ThreadPoolExecutor(2) as pool:
        list(pool.map(one, [(s, "default") for s in IDS] + [(ID, "sub")]))


def compact():
    out = {}
    for j, (s, k, b) in enumerate(
        [(i, "default", "g") for i in IDS] + [(ID, "sub", "g"), (ID, "default", "V")]
    ):
        d = read(s, k, b)
        cams, ci = np.unique(d.camera.to_numpy(str), return_inverse=True)
        out[f"c{j}"] = cams
        out[f"g{j}"] = np.c_[d.t.to_numpy(), d.flux.to_numpy(), ci]
    for name in ["15664", "15785", "ogle-I_o4", "ogle-V_o4"]:
        out[name] = np.loadtxt(C / f"{name}.dat")
    return out


def restore(archive, j):
    t, y, k = archive[f"g{j}"].T
    return pd.DataFrame(
        {
            "t": t,
            "flux": y,
            "camera": archive[f"c{j}"][k.astype(int)],
            "night": np.floor(t).astype(int),
        }
    )


def alternate(z, block):
    rng = np.random.default_rng(241723)
    x = [resample(dict(a, cycle=np.floor(a["cycle"] / block)), rng) for a in z]
    return np.std(np.linalg.norm(x[0], axis=1) - np.linalg.norm(x[1], axis=1), ddof=1)


def paired(z):
    # Test for a changed vector without taking a positive amplitude at low S/N.
    p = z[0]["b"] / z[0]["amp"]
    return p @ (z[0]["b"] - z[1]["b"]), np.sqrt(p @ (z[0]["cov"] + z[1]["cov"]) @ p)


def conditional(a, frequencies):
    X = np.c_[a["X"][:, :-2], a["w"][:, None] * design(a["t"], frequencies)]
    c = np.linalg.lstsq(X, a["y"], rcond=1e-9)[0][-2 * len(frequencies) :]
    return np.linalg.norm(c.reshape(2, -1), axis=0)


def wing(z, span=0.006):
    trial = F25 + np.linspace(-span, span, 241)
    amp, power = scan(z, trial)
    return trial[power.argmax()], amp[power.argmax()], amp.max()


def stress_ground(d):
    z, diff, sd = measure(d)
    print("32.83 d blocks", diff, sd, diff / sd)
    print("2,3,4 consecutive orbit errors", [alternate(z, i) for i in (2, 3, 4)])
    print("projected on early fitted phase", paired(z))
    print("sweep (frequency, amplitude at best, max amplitude)", [wing(a) for a in z])
    for cam in sorted(d.camera.unique()):
        x = [fit(d[d.camera != cam], w) for w in (WINDOWS[0], WINDOWS[-1])]
        print("omit camera", cam, x[0]["amp"] - x[1]["amp"])
    return z
