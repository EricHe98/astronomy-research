"""Remove identifying metadata before scoring. Freeze outputs before unmasking."""

import sys
from hashlib import sha256

import numpy as np
import pandas as pd
from astropy.io import fits
from gas_archive import S, sources
from gas_lines import OFFSETS, emission, test
from gas_sample import LEGACY, D, sha


def tag(key):
    return sha256(("Ca2026/" + key).encode()).hexdigest()[:18]


def mapping(mode):
    from gas_sample import panel

    q = panel(mode).copy()
    q["key"] = q.sdss_id.astype(str)
    q["sample"] = np.where(q.known.notna(), "known", "comparison" if mode == "pilot" else "search")
    if mode == "pilot":
        old = pd.DataFrame(
            [
                dict(known=k, key=x, telescope="earlier", sample="legacy")
                for k, items in LEGACY.items()
                for x in items
            ]
        )
        # Avoid floating-point conversion of integer source identifiers.
        for col in ["source_id", "sdss_id"]:
            q[col] = q[col].astype(str)
        q = pd.concat([q, old], ignore_index=True)
    q["tag"] = q.key.map(tag)
    assert q.tag.is_unique
    return q.sort_values("tag")


def extract(key, site):
    f = S / sources(key)[0]
    with fits.open(f, memmap=False) as hd:
        if site == "earlier":
            h = hd[1].data
            wave = 10 ** h["loglam"].astype(float)
            y, iv = h["flux"].astype(float), h["ivar"].astype(float)
            mask = h["or_mask"].astype(np.int64)
        else:
            assert int(hd[0].header["SDSS_ID"]) == int(key)
            ext = hd[{"apo25m": "BOSS/APO", "lco25m": "BOSS/LCO"}[site]]
            if ext.header["NAXIS2"] == 0:
                return None
            assert ext.header["NAXIS2"] == 1
            a = ext.data[0]
            assert int(a["sdss_id"]) == int(key) and a["telescope"].strip() == site
            wave, y, iv = [a[col].astype(float) for col in ("wavelength", "flux", "ivar")]
            mask = np.nan_to_num(a["pixel_flags"].astype(float), nan=-1.0).astype(np.int64)
    assert abs(np.median(np.diff(np.log10(wave))) - 0.0001) < 3.0e-7
    use = (wave >= 7700) & (wave <= 9450)
    return wave[use], y[use], iv[use], mask[use]


def evaluate(w, y, iv, mask):
    main = test(w, y, iv)
    check = iv.copy()
    # Flag union includes exposures that may already have been rejected in the coadd.
    # Use for sensitivity rather than treating the union as an all-exposures veto.
    check[(mask & ((1 << 23) | (1 << 27))) != 0] = 0
    extra = test(w, y, check)
    main.update(
        strict=extra["flag"], strict_eligible=extra["eligible"], strict_s=extra.get("score", np.nan)
    )
    for delta in OFFSETS:
        if delta == 0:
            continue
        v = test(w, y, iv, delta)
        for key in ("eligible", "flag", "score"):
            main[f"offset{delta:+.0f}_{key}"] = v.get(key, np.nan)
    return main


def trials(key, w, y, iv, base):
    q = test(w, y, iv, detail=True)
    if not q["eligible"]:
        return []
    out = []
    # Draw lines in flux space on the real continuum. Keep sky residuals and missing pixels.
    local = np.interp(w, q["w"], q["line"])
    for level in [8, 15, 30, 60]:
        for j in range(12):
            seed = int(sha256(f"{key}/{level}/{j}".encode()).hexdigest()[:16], 16)
            extra, speed, inc = emission(w, np.random.default_rng(seed), level)
            run = test(w, y + local * extra, iv)
            out.append(
                dict(
                    tag=key,
                    ew=level,
                    k=speed,
                    inc=inc,
                    trial=j,
                    initial=base["flag"],
                    hit=run["flag"],
                    score=run.get("score", np.nan),
                )
            )
    return out


def run(mode):
    if mode == "survey":
        from gas_results import calibrated

        assert calibrated()
    out = []
    plants = []
    jobs = mapping(mode)
    for n, r in enumerate(jobs.itertuples(), 1):
        v = extract(r.key, r.telescope)
        a = evaluate(*v) if v is not None else dict(eligible=False, flag=False, empty=True)
        out.append(dict(tag=r.tag, **a))
        if mode == "pilot" and v is not None:
            plants.extend(trials(r.tag, *v[:3], a))
        if n % 500 == 0:
            print(n, len(jobs), flush=True)
    for data, suffix in [(out, "scores"), (plants, "injections")]:
        if not data:
            continue
        dest = D / (mode + "_" + suffix + ".csv")
        pd.DataFrame(data).to_csv(dest, index=False, float_format="%.9g", lineterminator="\n")
        print(len(data), dest.name, sha(dest), flush=True)


if __name__ == "__main__":
    run(sys.argv[1])
